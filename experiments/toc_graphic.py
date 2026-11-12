#!/usr/bin/env python3
"""JCTC TOC graphic (3.25 in x 1.75 in) built from the real Fig. 1 source.

    python toc_graphic.py      # writes manuscript_figures/toc_graphic.svg (+ .png preview)

Takes the Fig. 1 panel (group g532) out of GMJ_Figures/overview.svg, the Inkscape source of
images/diagrams/overview2.png, keeps the circuit/cutting panel and the distributed-execution panel
(the two device-layout panels are dropped to fit the TOC size), and fills the empty strip under the
legend with one molecule from each benchmark set, drawn from the geometries in molecules/
(N2, H10, undecacene). All Fig. 1 elements keep their original ids, styles and fonts, so the file
opens in Inkscape as editable vector objects.
"""
import copy
import math
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SRC = HERE / 'GMJ_Figures' / 'overview.svg'
OUT = HERE / 'manuscript_figures' / 'toc_graphic.svg'
MOL = HERE / 'molecules'

NS = {'svg': 'http://www.w3.org/2000/svg',
      'inkscape': 'http://www.inkscape.org/namespaces/inkscape',
      'sodipodi': 'http://inkscape.sourceforge.net/DTD/sodipodi-0.dtd',
      'xlink': 'http://www.w3.org/1999/xlink'}
for k, v in NS.items():
    ET.register_namespace('' if k == 'svg' else k, v)
S = '{%s}' % NS['svg']

# Fig. 1 elements of the two middle (device-layout) panels and their incoming arrows
DROP = {'rect467', 'g531', 'g530', 'g486', 'g485', 'rect466', 'rect466-3', 'path467',
        'text823', 'text823-2-0', 'path464-7', 'path464-5-6'}
# distributed-execution panel, shifted left onto the dropped panels
SHIFT = ['rect467-0-4', 'g1', 'g2', 'rect466-6-7', 'text823-9-2']
DX = 396.0 * 0.2645833 - 642.0 * 0.2645833   # px -> mm user units: right panel starts where the middle one did

tree = ET.parse(SRC)
root = tree.getroot()
layer = root.find(".//svg:g[@id='layer1']", NS)
panel = layer.find("svg:g[@id='g532']", NS)
for child in list(layer):
    if child is not panel:
        layer.remove(child)

for child in list(panel):
    if child.get('id') in DROP:
        panel.remove(child)
shift = ET.SubElement(panel, S + 'g', {'id': 'distributed_panel', 'transform': f'translate({DX:.4f},0)'})
for eid in SHIFT:
    el = panel.find(f"*[@id='{eid}']")
    panel.remove(el)
    shift.append(el)

back = panel.find("svg:rect[@id='rect820-5']", NS)
x0, y0 = float(back.get('x')), float(back.get('y'))
w = float(back.get('width')) + DX
h = float(back.get('height'))
back.set('width', f'{w:.4f}')

# ---------------------------------------------------------------- molecules under the legend
BOX = (25.0, 184.0, 22.0, 44.5)  # x, y, w, h in the same units as the legend box (x 25, w 22)
mol = ET.SubElement(panel, S + 'g', {'id': 'molecules', '{%s}label' % NS['inkscape']: 'molecules'})
ET.SubElement(mol, S + 'rect', {
    'id': 'molecule_box', 'x': f'{BOX[0]}', 'y': f'{BOX[1]}', 'width': f'{BOX[2]}', 'height': f'{BOX[3]}',
    'style': 'fill:#ffffff;fill-opacity:1;stroke:#000000;stroke-width:0.2'})
TEXT = ("font-size:{size}px;font-family:'Times New Roman';-inkscape-font-specification:'Times New Roman';"
        "text-anchor:middle;fill:#000000")
COLORS = {'H': '#ffffff', 'C': '#606060', 'N': '#3050f8'}
RADII = {'H': 0.55, 'C': 0.45, 'N': 0.95}


def read_xyz(path):
    lines = path.read_text().split('\n')
    n = int(lines[0])
    atoms = [ln.split() for ln in lines[2:2 + n]]
    return [a[0] for a in atoms], np.array([[float(v) for v in a[1:4]] for a in atoms])


def project(xyz):
    """2D coordinates in the plane of largest extent (PCA), long axis horizontal."""
    c = xyz - xyz.mean(0)
    if len(c) < 3:
        return np.c_[np.linalg.norm(c, axis=1) * np.sign(c[:, np.argmax(np.abs(c).max(0))]), np.zeros(len(c))]
    _, _, vt = np.linalg.svd(c, full_matrices=False)
    return c @ vt[:2].T


def draw(name, path, cy, width, label, skip_h=False, bond_w=0.3):
    el, xyz = read_xyz(path)
    keep = [i for i, e in enumerate(el) if not (skip_h and e == 'H')]
    el, xyz = [el[i] for i in keep], xyz[keep]
    p = project(xyz)
    span = p[:, 0].max() - p[:, 0].min()
    s = width / span if span > 0 else 1.0
    cx = BOX[0] + BOX[2] / 2
    pts = [(cx + (x - (p[:, 0].max() + p[:, 0].min()) / 2) * s, cy - y * s) for x, y in p]
    g = ET.SubElement(mol, S + 'g', {'id': f'mol_{name}', '{%s}label' % NS['inkscape']: name})
    cut = 1.75 if el[0] == 'C' else (1.3 if 'H' in el and len(el) > 2 else 1.3)
    for i in range(len(el)):
        for j in range(i + 1, len(el)):
            d = np.linalg.norm(xyz[i] - xyz[j])
            if d < cut and not (el[i] == 'H' and el[j] == 'H' and len(el) > 2):
                n_lines = 3 if el[i] == el[j] == 'N' else 1
                for k in range(n_lines):
                    off = (k - (n_lines - 1) / 2) * 0.45
                    ET.SubElement(g, S + 'line', {
                        'x1': f'{pts[i][0]:.3f}', 'y1': f'{pts[i][1] + off:.3f}',
                        'x2': f'{pts[j][0]:.3f}', 'y2': f'{pts[j][1] + off:.3f}',
                        'style': f'stroke:#000000;stroke-width:{bond_w};stroke-linecap:round'})
    if not skip_h:
        for (x, y), e in zip(pts, el):
            ET.SubElement(g, S + 'circle', {'cx': f'{x:.3f}', 'cy': f'{y:.3f}', 'r': f'{RADII[e]}',
                                             'style': f'fill:{COLORS[e]};stroke:#000000;stroke-width:0.2'})
    t = ET.SubElement(g, S + 'text', {'x': f'{cx:.3f}', 'y': f'{cy + 5.2:.3f}', 'style': TEXT.format(size=2.6)})
    t.text = label
    return g


draw('N2', MOL / 'diatomics' / 'NN.xyz', BOX[1] + 5.0, 5.5, 'Diatomics')
draw('H10', MOL / 'hydrogen_chains' / 'H10.xyz', BOX[1] + 19.5, 18.5, 'Hydrogen chains')
draw('undecacene', MOL / 'n_acenes' / 'undecacene.xyz', BOX[1] + 34.0, 19.5, 'Polyacenes',
     skip_h=True, bond_w=0.22)

# ---------------------------------------------------------------- page: 3.25 x 1.75 in around the panel
pad_y = 1.0
vh = h + 2 * pad_y
vw = vh * 3.25 / 1.75
vx = x0 + w / 2 - vw / 2
root.set('width', '3.25in')
root.set('height', '1.75in')
root.set('viewBox', f'{vx:.4f} {y0 - pad_y:.4f} {vw:.4f} {vh:.4f}')
named = root.find('sodipodi:namedview', NS)
if named is not None:
    root.remove(named)
bg = ET.Element(S + 'rect', {'id': 'toc_background', 'x': f'{vx:.4f}', 'y': f'{y0 - pad_y:.4f}',
                             'width': f'{vw:.4f}', 'height': f'{vh:.4f}', 'style': 'fill:#ffffff'})
layer.insert(0, bg)
root.set('{%s}docname' % NS['sodipodi'], OUT.name)

OUT.parent.mkdir(exist_ok=True)
tree.write(OUT, xml_declaration=True, encoding='UTF-8')
subprocess.run(['inkscape', str(OUT), '--export-type=png', '--export-dpi=300',
                f'--export-filename={OUT.with_suffix(".png")}'], check=True, capture_output=True)
print('wrote', OUT, 'and', OUT.with_suffix('.png'))
