#!/usr/bin/env python3
"""JCTC TOC graphic (3.25 in x 1.75 in) for the dLUCJ paper, as an Inkscape-editable SVG.

Every element is a native SVG shape or text object, grouped into Inkscape layers:
molecules, circuit, workflow, labels. Colors follow experiments/uoft_style.py.
"""
import math
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "manuscript_figures/toc_graphic.svg"
W, H = 1170, 630                    # 360 user units per inch -> 3.25 x 1.75 in
BLUE, TEAL, PURPLE, RED = '#1E3765', '#007FA3', '#6D247A', '#DC4633'
INK, GREY, LIGHT = '#1a1a1a', '#6b6b6b', '#d9d9d9'
FONT = "font-family:Arial,Helvetica,'DejaVu Sans',sans-serif"

layers = {k: [] for k in ['molecules', 'circuit', 'workflow', 'labels']}


def text(layer, x, y, s, size=22, color=INK, anchor='middle', weight='normal', style=''):
    layers[layer].append(
        f'<text x="{x:.1f}" y="{y:.1f}" style="{FONT};font-size:{size}px;fill:{color};'
        f'font-weight:{weight};text-anchor:{anchor};{style}">{s}</text>')


def sub(s):
    return f'<tspan style="font-size:70%" baseline-shift="sub">{s}</tspan>'


def sup(s):
    return f'<tspan style="font-size:70%" baseline-shift="super">{s}</tspan>'


def rect(layer, x, y, w, h, fill, rx=6, stroke='none', sw=0, extra=''):
    layers[layer].append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" '
                         f'style="fill:{fill};stroke:{stroke};stroke-width:{sw}{extra}"/>')


def line(layer, x1, y1, x2, y2, color=INK, sw=2, extra=''):
    layers[layer].append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
                         f'style="stroke:{color};stroke-width:{sw}{extra}"/>')


def circle(layer, cx, cy, r, fill, stroke='none', sw=0):
    layers[layer].append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" '
                         f'style="fill:{fill};stroke:{stroke};stroke-width:{sw}"/>')


def arrow(layer, x1, y1, x2, y2, color=INK, sw=3):
    layers[layer].append(f'<path d="M {x1:.1f},{y1:.1f} L {x2:.1f},{y2:.1f}" '
                         f'style="fill:none;stroke:{color};stroke-width:{sw};marker-end:url(#arrow)"/>')


# ------------------------------------------------------------------ molecules (left column)
MX = 165
text('labels', MX, 52, 'Benchmark systems', 24, INK, weight='bold')

# diatomic: N2 (two atoms, triple bond)
y0 = 120
ax1, ax2 = MX - 45, MX + 45
for dy in (-9, 0, 9):
    line('molecules', ax1, y0 + dy, ax2, y0 + dy, GREY, 3)
for x in (ax1, ax2):
    circle('molecules', x, y0, 24, BLUE, '#ffffff', 2)
    text('molecules', x, y0 + 8, 'N', 22, '#ffffff', weight='bold')
text('labels', MX, y0 + 58, '35 diatomics', 20, GREY)

# hydrogen chain
y1 = 255
n_h, sp = 8, 34
x_start = MX - sp * (n_h - 1) / 2
skip = (3, 4)
for i in range(n_h - 1):
    if i in (2, 3, 4):
        continue
    line('molecules', x_start + i * sp, y1, x_start + (i + 1) * sp, y1, GREY, 3)
for i in range(n_h):
    if i in skip:
        continue
    circle('molecules', x_start + i * sp, y1, 12, LIGHT, GREY, 2)
text('molecules', x_start + 3.5 * sp, y1 + 7, '···', 26, GREY, weight='bold')
text('labels', MX, y1 + 45, 'H' + sub('2') + '–H' + sub('50') + ' chains', 20, GREY)

# polyacene: 5 fused rings with an ellipsis (pointy-top hexagons sharing vertical edges)
y2 = 410
r = 21
dx = math.sqrt(3) * r
n_ring = 5
cx0 = MX - dx * (n_ring - 1) / 2
for k in range(n_ring):
    cx = cx0 + k * dx
    pts = ' '.join(f'{cx + r * math.cos(math.radians(90 + 60 * j)):.1f},{y2 + r * math.sin(math.radians(90 + 60 * j)):.1f}'
                   for j in range(6))
    style = f'fill:none;stroke:{INK};stroke-width:3;stroke-linejoin:round'
    if k == 2:
        style = f'fill:none;stroke:{GREY};stroke-width:3;stroke-dasharray:6,5;stroke-linejoin:round'
    layers['molecules'].append(f'<polygon points="{pts}" style="{style}"/>')
text('labels', MX, y2 + 58, '4 polyacenes, C' + sub('46') + '–C' + sub('86'), 20, GREY)
text('labels', MX, y2 + 88, 'up to 172 qubits', 20, GREY)

# divider
line('labels', 322, 30, 322, 600, LIGHT, 2)

# ------------------------------------------------------------------ circuit (middle)
CX0, CX1 = 372, 770
text('labels', (CX0 + CX1) / 2, 52, 'LUCJ cut at the α–β boundary', 24, INK, weight='bold')
ya = [105, 140, 175]         # alpha wires
yb = [335, 370, 405]         # beta wires
for y in ya + yb:
    line('circuit', CX0 + 35, y, CX1 - 10, y, INK, 1.5)
text('circuit', CX0 + 12, 150, 'α', 34, PURPLE, weight='bold')
text('circuit', CX0 + 12, 380, 'β', 34, TEAL, weight='bold')


def gate_col(x, w, label, ys, color):
    rect('circuit', x, ys[0] - 22, w, ys[-1] - ys[0] + 44, color, rx=5)
    text('circuit', x + w / 2, (ys[0] + ys[-1]) / 2 + 9, label, 24, '#ffffff')


gate_col(CX0 + 50, 70, 'e' + sup('K'), ya, PURPLE)
gate_col(CX0 + 132, 78, 'e' + sup('iJ' + '<tspan style="font-size:80%">αα</tspan>'), ya, PURPLE)
gate_col(CX0 + 50, 70, 'e' + sup('K'), yb, TEAL)
gate_col(CX0 + 132, 78, 'e' + sup('iJ' + '<tspan style="font-size:80%">ββ</tspan>'), yb, TEAL)
gate_col(CX1 - 90, 74, 'e' + sup('−K'), ya, PURPLE)
gate_col(CX1 - 90, 74, 'e' + sup('−K'), yb, TEAL)

# opposite-spin controlled-phase gates crossing the cut
for i, x in enumerate([CX0 + 228, CX0 + 258, CX0 + 288]):
    line('circuit', x, ya[i], x, yb[i], RED, 3)
    circle('circuit', x, ya[i], 7, RED)
    circle('circuit', x, yb[i], 7, RED)
text('circuit', CX0 + 220, 232, 'CP(θ)', 20, RED, anchor='end', weight='bold')

# QPD cut
line('circuit', CX0 + 20, 272, CX1 - 10, 272, RED, 3, ';stroke-dasharray:12,8')
text('circuit', CX1 - 10, 262, 'QPD cut', 21, RED, anchor='end', weight='bold')

# chips under the circuit: alpha and beta halves on separate QPUs


def chip(x, y, w, h, color, label):
    for k in range(5):  # pins
        px = x + 10 + k * (w - 20) / 4
        line('workflow', px, y - 8, px, y, GREY, 3)
        line('workflow', px, y + h, px, y + h + 8, GREY, 3)
    rect('workflow', x, y, w, h, color, rx=8)
    text('workflow', x + w / 2, y + h / 2 + 8, label, 21, '#ffffff', weight='bold')


chip(CX0 + 40, 480, 150, 62, PURPLE, 'QPU α')
chip(CX1 - 190, 480, 150, 62, TEAL, 'QPU β')
text('labels', (CX0 + CX1) / 2, 590, 'half the qubits per processor', 20, GREY)

line('labels', 800, 30, 800, 600, LIGHT, 2)

# ------------------------------------------------------------------ workflow (right column)
RX = 985
text('labels', RX, 52, 'Recombine and solve', 24, INK, weight='bold')


def box(y, h, fill, lines_, color='#ffffff'):
    rect('workflow', RX - 160, y, 320, h, fill, rx=12)
    for i, s in enumerate(lines_):
        text('workflow', RX, y + h / 2 + 8 + (i - (len(lines_) - 1) / 2) * 28, s, 21, color)


box(95, 78, LIGHT, ['recombine counts with', 'quasi-probabilities'], INK)
arrow('workflow', RX, 178, RX, 212)
box(218, 78, LIGHT, ['configuration recovery'], INK)
arrow('workflow', RX, 301, RX, 335)
box(341, 78, BLUE, ['SQD diagonalization', 'on classical HPC'])
arrow('workflow', RX, 424, RX, 458)
text('workflow', RX, 505, 'E' + sub('dLUCJ') + ' ≈ E' + sub('LUCJ'), 32, INK, weight='bold')
text('labels', RX, 560, 'within 0.45 mE' + sub('h') + ' up to 36 qubits,', 20, GREY)
text('labels', RX, 588, 'a path to multi-QPU chemistry', 20, GREY)

# ------------------------------------------------------------------ assemble
defs = (f'<defs><marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="5" markerHeight="5" '
        f'orient="auto-start-reverse"><path d="M 0 0 L 10 5 L 0 10 z" style="fill:{INK}"/></marker></defs>')
body = [f'<rect x="0" y="0" width="{W}" height="{H}" style="fill:#ffffff" id="background"/>']
for name, els in layers.items():
    body.append(f'<g inkscape:groupmode="layer" inkscape:label="{name}" id="layer_{name}">')
    body += ['  ' + e for e in els]
    body.append('</g>')
svg = (f'<?xml version="1.0" encoding="UTF-8"?>\n'
       f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" '
       f'width="3.25in" height="1.75in" viewBox="0 0 {W} {H}">\n{defs}\n' + '\n'.join(body) + '\n</svg>\n')
open(OUT, 'w').write(svg)
print('wrote', OUT)
