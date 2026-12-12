"""Automatic layout check: reports any text that crosses a line, an arrow, a marker, a shape border or another text.
Texts inside their own box or circle (node labels) and badge texts with a background box are allowed on their shape."""
import numpy as np
from matplotlib.text import Text
from matplotlib.patches import Patch, Circle, FancyBboxPatch
from matplotlib.collections import PathCollection
def _seg_hits_box(p, q, b):
    x0, y0, x1, y1 = b
    if max(p[0], q[0]) < x0 or min(p[0], q[0]) > x1 or max(p[1], q[1]) < y0 or min(p[1], q[1]) > y1: return False
    for t in np.linspace(0, 1, 24):
        x, y = p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])
        if x0 < x < x1 and y0 < y < y1: return True
    return False
def check(fig, name, pad=0.5):
    fig.canvas.draw(); r = fig.canvas.get_renderer(); issues = []
    texts = []
    for ax in fig.axes:
        for t in ax.texts + [ax.title, ax._left_title, ax._right_title]:
            if t.get_text().strip() and t.get_visible(): texts.append((ax, t))
        leg = ax.get_legend()
        if leg: texts += [(ax, t) for t in leg.get_texts()]
    texts += [(None, t) for t in fig.texts if t.get_text().strip()]
    boxes = []
    for ax, t in texts:
        e = t.get_window_extent(r); boxes.append((t, (e.x0 + pad, e.y0 + pad, e.x1 - pad, e.y1 - pad)))
    for ax in fig.axes:
        lines = [l for l in ax.lines if l.get_visible() and len(l.get_xydata()) > 1]
        for t, b in boxes:
            if t.axes is not ax and t not in ax.texts: continue
            badge = t.get_bbox_patch() is not None
            host = None
            for pch in ax.patches:
                if isinstance(pch, (Circle, FancyBboxPatch)) and pch.get_visible():
                    e = pch.get_window_extent(r)
                    if e.x0 <= b[0] and e.y0 <= b[1] and e.x1 >= b[2] and e.y1 >= b[3] and pch.get_facecolor()[3] > 0.9: host = e; break
            hb = (b if host is None else (max(b[0], host.x1), b[1], b[2], b[3]))
            for l in lines:
                xy = l.get_transform().transform(l.get_xydata())
                if host is not None: continue          # label inside an opaque node: lines underneath are hidden
                if any(_seg_hits_box(xy[k], xy[k + 1], b) for k in range(len(xy) - 1)) and not badge:
                    issues.append(f'text "{t.get_text()[:30]}" crosses a line'); break
            for pch in ax.patches:
                if not pch.get_visible() or host is not None: continue
                path = pch.get_path().transformed(pch.get_transform()); ext = pch.get_window_extent(r)
                inside = ext.x0 <= b[0] and ext.y0 <= b[1] and ext.x1 >= b[2] and ext.y1 >= b[3]
                if inside and isinstance(pch, (Circle, FancyBboxPatch)): continue          # label inside its own node
                if badge: continue
                verts = path.vertices
                if isinstance(pch, (Circle, FancyBboxPatch)):
                    # border only
                    if any(_seg_hits_box(verts[k], verts[k + 1], b) for k in range(len(verts) - 1)):
                        issues.append(f'text "{t.get_text()[:30]}" crosses a shape'); break
                else:
                    if any(_seg_hits_box(verts[k], verts[k + 1], b) for k in range(len(verts) - 1)):
                        issues.append(f'text "{t.get_text()[:30]}" crosses an arrow'); break
            for c in ax.collections:
                if isinstance(c, PathCollection) and len(c.get_offsets()):
                    pts = c.get_offset_transform().transform(c.get_offsets())
                    if any(b[0] - 3 < x < b[2] + 3 and b[1] - 3 < y < b[3] + 3 for x, y in pts):
                        issues.append(f'text "{t.get_text()[:30]}" crosses a marker'); break
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i][1], boxes[j][1]
            if a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]:
                issues.append(f'texts "{boxes[i][0].get_text()[:20]}" and "{boxes[j][0].get_text()[:20]}" overlap')
    issues = sorted(set(issues))
    print(f'[layout] {name}: {"OK" if not issues else str(len(issues)) + " issue(s)"}')
    for s in issues[:12]: print('    ', s)
    return issues
