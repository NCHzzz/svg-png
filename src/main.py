"""
CLI: PNG -> contour trace -> perpendicular midpoints -> chain -> dedupe
-> junction/cap resolution -> simplify -> SVG.
"""

import os
import sys
import argparse
from png_decode import decode_png
from centerline_extract import binarize, extract_centerline_paths
from skeleton_graph import (split_on_clearance_jumps, dedupe_paths,
                            prune_covered_fragments, resolve_junctions,
                            finalize_topology, merge_collinear_paths,
                            trim_junction_drift, plen, dt_at)
from path_fit import (rdp_simplify, fit_line_if_straight, resample_polyline,
                      smooth_polyline, snap_axis_aligned, remove_spikes)
from svg_writer import write_svg
from raster import rasterize_polylines_fast, compute_similarity, densify_polyline

RDP_EPSILON = 2.0
STRAIGHT_MAX_ERROR = 3.0
SAMPLE_STEP = 2
RESAMPLE_SPACING = 4.0
SMOOTH_WINDOW = 3
# Final pass: the 4 px resample used for smoothing leaves dense collinear
# points; a light RDP strips them so straight strokes emit just 2 points
# (clean node structure when the SVG is edited in Figma/Illustrator).
FINAL_RDP_EPSILON = 0.75

# ước lượng độ dày nét vẽ gốc hoặc lấy 45 làm gốc
def estimate_stroke_width(paths, dt, w, h):
    """Upper-quartile (72nd pct) clearance along centerlines x2 = stroke width."""
    clear = sorted(dt_at(dt, x, y, w, h) for p in paths for (x, y) in p)
    if not clear:
        return 45
    # Ridge clearance (upper quartile) tracks full stroke width better than
    # the global median, which is pulled down by junction blobs.
    half = clear[int(len(clear) * 0.72)]
    return max(40, min(80, int(round(2.0 * half))))


# ── Width calibration: pick the stroke width that best re-draws the mask ──
_CAL_SIZE = 256  # metric grid (same resolution the scoring suite uses)


def _downsample_mask(mask, w, h, size=_CAL_SIZE):
    grid = bytearray(size * size)
    for y in range(size):
        row = mask[y * h // size]
        base = y * size
        for x in range(size):
            if row[x * w // size]:
                grid[base + x] = 1
    return grid


def calibrate_stroke_width(paths, mask, w, h, initial):
    """Refine the stroke width by directly optimizing reconstruction IoU
    against the input mask (reference-independent: uses only the PNG).
    The clearance percentile gives a good initial guess; junction blobs and
    cap geometry bias it by a few px, which this search removes. Scoring
    goes through raster.py — the exact model test_compare.py measures with."""
    """Tinh chỉnh độ rộng nét bằng cách tối ưu trực tiếp IoU tái tạo so với
    mask đầu vào (không phụ thuộc reference: chỉ dùng PNG). Percentile
    clearance cho ước lượng ban đầu tốt; blob junction và hình học đầu nét
    làm lệch vài px — bước tìm kiếm này khử độ lệch đó. Chấm điểm qua
    raster.py — đúng mô hình mà test_compare.py dùng để đo."""
    target = _downsample_mask(mask, w, h)
    dense = [densify_polyline(p, 1.0) for p in paths]

    def _score(width_px):
        grid = rasterize_polylines_fast(dense, _CAL_SIZE, _CAL_SIZE,
                                        width_px * _CAL_SIZE / 1024.0)
        return compute_similarity(target, grid)[0]

    best_w, best_iou = initial, -1.0
    for cand in range(max(40, initial - 8), min(80, initial + 8) + 1, 2):
        iou = _score(cand)
        if iou > best_iou:
            best_iou, best_w = iou, cand
    # thu hẹp bước 1px quanh ứng viên tốt nhất
    for cand in (best_w - 1, best_w + 1):
        if 40 <= cand <= 80:
            iou = _score(cand)
            if iou > best_iou:
                best_iou, best_w = iou, cand
    return best_w, best_iou


def process_one(png_path, svg_path, **kwargs):
    stroke_width = kwargs.get("stroke_width")  # None = auto-estimate
    sample_step = kwargs.get("sample_step", SAMPLE_STEP)
    spacing = kwargs.get("spacing", RESAMPLE_SPACING)
    smooth_window = kwargs.get("smooth_window", SMOOTH_WINDOW)
    rdp_epsilon = kwargs.get("rdp_epsilon", RDP_EPSILON)
    straight_max_error = kwargs.get("straight_max_error", STRAIGHT_MAX_ERROR)

    print(f"Processing: {png_path}")
    w, h, pixels = decode_png(png_path) # decode ảnh trả về  width, height, pixel array (RGB/A)
    mask = binarize(pixels, w, h) # tạo mask nhị phân từ pixel array (0/1)

    # trích centerline paths từ mask nhị phân, Dùng distance transform dt để tìm đường giữa nét. 
    # Mỗi path = list điểm (x,y). sample_step = bước lấy mẫu pixel.
    paths, dt = extract_centerline_paths(mask, w, h, sample_step)
    
    # Tách path tại điểm DT nhảy đột ngột — dấu hiệu path đi từ nét hẹp sang vùng junction rộng. 
    # Chia thành nhiều đoạn độc lập
    paths = split_on_clearance_jumps(paths, dt, w, h)
    
    # Bỏ path trùng lặp (cùng region không gian). Giữ path clearance cao hơn (gần ridge hơn)
    paths = dedupe_paths(paths, dt, w, h)
    
    # Cắt đoạn ngắn bị path khác phủ kín — rác dư thừa
    paths = prune_covered_fragments(paths, dt, w, h)

    # Cắt phần đuôi path trôi vào blob junction (clearance cao bất thường)
    # để bước nối junction gắn lại bằng đoạn thẳng sạch thay vì móc cong.
    paths = trim_junction_drift(paths, dt, w, h)

    if stroke_width is None:
        stroke_width = estimate_stroke_width(paths, dt, w, h)
        print(f"  Estimated stroke width: {stroke_width}")

    # Mảnh ngắn (lọt trong vùng junction) thường cong vẹo do midpoint drift
    # ở junction góc hẹp — ép thẳng để mối nối sau đó là đoạn thẳng sạch,
    # thay vì giữ nguyên hình móc chữ S.
    paths = [fit_line_if_straight(p, max(3.0, 0.18 * plen(p)))
             if plen(p) < 1.4 * stroke_width else p
             for p in paths]

    # Tại điểm giao nét (junction), quyết định path nào nối vào nào. 
    # cap_clearance = bán kính nét, dùng để nhận diện vùng đỉnh/endcap.
    paths = resolve_junctions(paths, mask, dt, w, h,
                              cap_clearance=stroke_width / 2.0)
    
    # Hoàn thiện cấu trúc đồ thị: nối/cắt path cho đúng topology nét cuối
    paths = finalize_topology(paths, mask, dt, w, h, stroke_width)
    
    # Ghép path thẳng hàng (gần như cùng hướng) thành 1 path dài.
    paths = merge_collinear_paths(paths)
    
    # Cắt rác ngắn hơn 0.75 * stroke_width — sau khi topology đã ổn định.
    paths = prune_covered_fragments(paths, dt, w, h, max_len=stroke_width * 0.75)

    simplified = []
    for p in paths:
        if len(p) < 2 or plen(p) < 8.0: # skip path quá ngắn
            continue
        sp = remove_spikes(p) # loại bỏ spike (điểm nhọn) trong path
        sp = rdp_simplify(sp, rdp_epsilon) # Ramer-Douglas-Peucker, giảm điểm giữ độ chính xác
        sp = fit_line_if_straight(sp, straight_max_error) # nếu path gần thẳng (sai số < 3.0px) → thay bằng 2 điểm đầu/cuối.
        sp = snap_axis_aligned(sp) # snap điểm gần trục ngang/dọc về đúng trục (đường thẳng sạch).
        if len(sp) < 2 or plen(sp) < 6.0:
            continue
        sp = resample_polyline(sp, spacing) # resample lại path theo khoảng cách spacing (mặc định 4px)
        sp = smooth_polyline(sp, smooth_window) # trung bình trượt window 3 điểm → khử răng cưa
        sp = snap_axis_aligned(sp) # lần 2 — snap lại sau smooth
        sp = rdp_simplify(sp, FINAL_RDP_EPSILON) # bỏ điểm resample thừa: đoạn thẳng chỉ còn 2 điểm đầu/cuối
        if len(sp) >= 2 and plen(sp) >= 6.0:
            simplified.append(sp)

    # Hiệu chỉnh width lần cuối trên hình học đã đơn giản hoá — chọn width
    # tái tạo mask tốt nhất (chỉ khi auto, không ghi đè width người dùng chọn).
    if kwargs.get("stroke_width") is None:
        stroke_width, cal_iou = calibrate_stroke_width(simplified, mask, w, h, stroke_width)
        print(f"  Calibrated stroke width: {stroke_width} (recon IoU ~{cal_iou:.3f})")

    print(f"  Paths: {len(simplified)}")
    write_svg(svg_path, simplified, w, h, stroke_width)
    print(f"  Written: {svg_path}")


def _process_safe(png_path, svg_path, kwargs):
    """process_one + bắt lỗi per-file, dùng được cho cả serial lẫn Pool worker."""
    try:
        process_one(png_path, svg_path, **kwargs)
    except Exception as e:
        print(f"  ERROR {os.path.basename(png_path)}: {e}")
        import traceback
        traceback.print_exc()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('input_dir', nargs='?', default='data/input')
    p.add_argument('output_dir', nargs='?', default='out')
    p.add_argument('--stroke-width', type=int, default=None,
                   help='SVG stroke width (default: auto per shape)')
    p.add_argument('--spacing', type=float, default=RESAMPLE_SPACING)
    p.add_argument('--smooth-window', type=int, default=SMOOTH_WINDOW)
    p.add_argument('--sample-step', type=int, default=SAMPLE_STEP)
    p.add_argument('--rdp-epsilon', type=float, default=RDP_EPSILON)
    p.add_argument('--jobs', type=int, default=0,
                   help='parallel worker processes for batch conversion '
                        '(0 = auto: one per CPU core, capped at file count; 1 = serial)')
    args = p.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    pngs = sorted(f for f in os.listdir(args.input_dir) if f.lower().endswith('.png'))
    if not pngs:
        print("No PNGs found in", args.input_dir)
        sys.exit(1)

    kwargs = dict(
        stroke_width=args.stroke_width,
        spacing=args.spacing,
        smooth_window=args.smooth_window,
        sample_step=args.sample_step,
        rdp_epsilon=args.rdp_epsilon,
    )
    tasks = [(os.path.join(args.input_dir, pf),
              os.path.join(args.output_dir, os.path.splitext(pf)[0] + '.svg'),
              kwargs) for pf in pngs]
    jobs = args.jobs if args.jobs > 0 else min(os.cpu_count() or 1, len(tasks))

    print(f"Found {len(pngs)} PNG(s), {jobs} worker(s)")
    print("=" * 60)
    if jobs > 1 and len(tasks) > 1:
        # Mỗi ảnh độc lập hoàn toàn -> chia cho nhiều tiến trình.
        # (log per-file có thể xen kẽ giữa các worker)
        from multiprocessing import Pool
        with Pool(jobs) as pool:
            pool.starmap(_process_safe, tasks)
    else:
        for t in tasks:
            _process_safe(*t)
    print("=" * 60)
    print("Done!")


if __name__ == '__main__':
    main()
