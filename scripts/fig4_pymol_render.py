# -*- coding: utf-8 -*-
"""Render Fig4 panels a/c/d with PyMOL (headless) for the JCIM revision."""
import os

import numpy as np
from PIL import Image, ImageChops
import pymol2

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STRUC = os.path.join(ROOT, "data", "structures")
OUT = os.path.join(ROOT, "results", "figs")


def crop_white(path, pad=30):
    im = Image.open(path).convert("RGB")
    bg = Image.new("RGB", im.size, (255, 255, 255))
    bbox = ImageChops.difference(im, bg).getbbox()
    if bbox:
        x0, y0, x1, y1 = bbox
        im = im.crop((max(0, x0 - pad), max(0, y0 - pad),
                      min(im.width, x1 + pad), min(im.height, y1 + pad)))
        im.save(path)

C830 = [183, 184, 185, 186, 187, 218, 219, 222, 223, 226, 232, 238, 239, 241, 242, 243, 244, 245]
CONTACT830 = "+".join(map(str, C830))
KEY830 = "184+238+241+243+244"
KEY9 = "187+242+245+247+248"

BASE = [
    "bg_color white",
    "set ray_shadows, 0",
    "set antialias, 2",
    "set cartoon_fancy_helices, 1",
    "set cartoon_smooth_loops, 1",
    "set stick_radius, 0.16",
    "set sphere_scale, 0.25",
    "set depth_cue, 0",
    "set specular, 0.25",
]


def setup(cmd, pid, lig):
    cmd.reinitialize()
    cmd.load(os.path.join(STRUC, pid + ".pdb"), "s")
    for c in BASE:
        cmd.do(c)
    cmd.remove("not chain A or solvent")
    cmd.hide("everything")
    cmd.show("cartoon", "s and polymer.protein")
    cmd.color("grey80", "s and polymer.protein")
    cmd.show("sticks", "s and resn " + lig)
    cmd.color("orange", "s and resn " + lig)
    cmd.set("stick_radius", 0.20)


def render(cmd, path, w=1400, h=1100):
    cmd.png(path, width=w, height=h, dpi=300, ray=1)


with pymol2.PyMOL() as p:
    cmd = p.cmd
    # a: full catalytic domain with 18 contact positions and RS1
    setup(cmd, "830C", "RS1")
    cmd.show("spheres", "s and name CA and resi " + CONTACT830)
    cmd.color("marine", "s and name CA and resi " + CONTACT830)
    cmd.set("sphere_scale", 0.42)
    cmd.set("cartoon_transparency", 0.80)
    cmd.zoom("(s and resi " + CONTACT830 + ") or (s and resn RS1)", 6.5)
    render(cmd, os.path.join(OUT, "fig4_pymol_a.png"), 1500, 1100)
    crop_white(os.path.join(OUT, "fig4_pymol_a.png"))

    # c: zoom on RS1 pocket (MMP13 830C), faint cartoon and contact side chains
    setup(cmd, "830C", "RS1")
    cmd.show("sticks", "s and resi " + KEY830 + " and polymer.protein")
    cmd.color("marine", "s and resi " + KEY830 + " and polymer.protein")
    cmd.set("cartoon_transparency", 0.78)
    cmd.zoom("s and resn RS1", 6.0)
    render(cmd, os.path.join(OUT, "fig4_pymol_c.png"), 1100, 1000)
    crop_white(os.path.join(OUT, "fig4_pymol_c.png"))

    # d: zoom on E40 pocket (MMP9 4WZV)
    setup(cmd, "4WZV", "E40")
    cmd.show("sticks", "s and resi " + KEY9 + " and polymer.protein")
    cmd.color("marine", "s and resi " + KEY9 + " and polymer.protein")
    cmd.set("cartoon_transparency", 0.78)
    cmd.zoom("s and resn E40", 6.0)
    render(cmd, os.path.join(OUT, "fig4_pymol_d.png"), 1100, 1000)
    crop_white(os.path.join(OUT, "fig4_pymol_d.png"))

print("wrote fig4_pymol_{a,c,d}.png")
