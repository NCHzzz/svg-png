"""
Shared rasterization model: polylines -> binary grid, round-cap stroke
stamping, and IoU/Dice scoring. Used by BOTH the scoring suite
(test_compare.py) and the in-pipeline stroke-width calibration (main.py),
so the width the pipeline optimizes is measured by the exact same model
the suite scores with.

Mô hình rasterize dùng chung: polyline -> lưới nhị phân, quét nét nắp tròn,
và chấm IoU/Dice. Dùng cho CẢ bộ chấm điểm (test_compare.py) lẫn bước hiệu
chỉnh độ rộng nét trong pipeline (main.py), để width mà pipeline tối ưu được
đo bằng đúng mô hình mà bộ chấm dùng.
"""

import math


def rasterize_polylines(polylines, width=256, height=256, stroke_width=11):
    """
    Rasterize a list of polylines to a binary grid.
    Uses Bresenham-like line drawing with stroke width.
    """
    grid = bytearray(width * height)
    for poly in polylines:
        _draw_polyline(grid, poly, width, height, stroke_width)
    return grid


def _draw_polyline(grid, points, width, height, stroke_width):
    sw = stroke_width

    if len(points) == 1:
        points = [points[0], points[0]]

    for i in range(1, len(points)):
        x0, y0 = points[i-1]
        x1, y1 = points[i]

        # Scale from 1024 to grid size
        sx0 = x0 * width / 1024.0
        sy0 = y0 * height / 1024.0
        sx1 = x1 * width / 1024.0
        sy1 = y1 * height / 1024.0

        # Draw thick line (simplified: fill rect around each segment point)
        dist = math.sqrt((sx1-sx0)**2 + (sy1-sy0)**2)
        steps = max(1, int(dist))
        for s in range(steps + 1):
            t = s / max(steps, 1)
            cx = sx0 + t * (sx1 - sx0)
            cy = sy0 + t * (sy1 - sy0)
            # Draw circle of radius sw/2
            r = sw / 2.0
            for dy in range(-int(r)-1, int(r)+2):
                for dx in range(-int(r)-1, int(r)+2):
                    if dx*dx + dy*dy <= r*r:
                        gx = int(cx + dx)
                        gy = int(cy + dy)
                        if 0 <= gx < width and 0 <= gy < height:
                            grid[gy * width + gx] = 1

    return grid


def compute_similarity(grid1, grid2):
    """Compute IoU and Dice score between two binary grids."""
    total = len(grid1)
    intersection = sum(1 for i in range(total) if grid1[i] and grid2[i])
    union = sum(1 for i in range(total) if grid1[i] or grid2[i])
    both = sum(grid1) + sum(grid2)

    if union == 0:
        iou = 1.0
    else:
        iou = intersection / union

    if both == 0:
        dice = 1.0
    else:
        dice = 2 * intersection / both

    return iou, dice


def rasterize_polylines_fast(polylines, width=256, height=256, stroke_width=11):
    """Same output grid as rasterize_polylines, computed faster.

    A stamped disc only depends on the integer cell of its center
    (int(cx+dx) == int(cx)+dx for integer dx), so duplicate centers are
    collapsed into a set first and each unique center is stamped once with
    a precomputed disc. Used by the width-calibration search, which scores
    many candidate widths per shape.

    Cùng lưới kết quả với rasterize_polylines nhưng nhanh hơn: đĩa stamp chỉ
    phụ thuộc ô nguyên của tâm, nên gom các tâm trùng nhau vào set trước rồi
    stamp mỗi tâm duy nhất một lần với đĩa tính sẵn."""
    sw = stroke_width
    centers = set()
    for points in polylines:
        if len(points) == 1:
            points = [points[0], points[0]]
        for i in range(1, len(points)):
            sx0 = points[i-1][0] * width / 1024.0
            sy0 = points[i-1][1] * height / 1024.0
            sx1 = points[i][0] * width / 1024.0
            sy1 = points[i][1] * height / 1024.0
            dist = math.sqrt((sx1-sx0)**2 + (sy1-sy0)**2)
            steps = max(1, int(dist))
            for s in range(steps + 1):
                t = s / max(steps, 1)
                centers.add((int(sx0 + t * (sx1 - sx0)),
                             int(sy0 + t * (sy1 - sy0))))

    r = sw / 2.0
    # Near the left/top border, int(cx+dx) != int(cx)+dx for negative sums
    # (truncation toward zero) — fall back to the reference implementation
    # there so the grids stay bit-identical.
    # Gần mép trái/trên, int(cx+dx) != int(cx)+dx khi tổng âm (truncate về 0)
    # — rơi về bản tham chiếu để lưới giống hệt từng bit.
    if centers and (min(c[0] for c in centers) <= r + 1 or
                    min(c[1] for c in centers) <= r + 1):
        return rasterize_polylines(polylines, width, height, stroke_width)
    rr = r * r
    ri = int(r)
    disc = [(dx, dy) for dy in range(-ri - 1, ri + 2)
            for dx in range(-ri - 1, ri + 2) if dx*dx + dy*dy <= rr]
    grid = bytearray(width * height)
    for cx, cy in centers:
        for dx, dy in disc:
            gx, gy = cx + dx, cy + dy
            if 0 <= gx < width and 0 <= gy < height:
                grid[gy * width + gx] = 1
    return grid


def densify_polyline(poly, step=1.0):
    """Insert points so consecutive points are at most `step` apart —
    matches the point density the scoring suite feeds the rasterizer."""
    """Chèn điểm để hai điểm liên tiếp cách nhau tối đa `step` — khớp mật độ
    điểm mà bộ chấm đưa vào rasterizer."""
    if len(poly) < 2:
        return list(poly)
    out = [poly[0]]
    for i in range(1, len(poly)):
        px, py = poly[i - 1]
        x, y = poly[i]
        dist = math.hypot(x - px, y - py)
        if dist > step:
            segs = max(1, int(dist / step))
            for s in range(1, segs):
                t = s / segs
                out.append((px + t * (x - px), py + t * (y - py)))
        out.append((x, y))
    return out
