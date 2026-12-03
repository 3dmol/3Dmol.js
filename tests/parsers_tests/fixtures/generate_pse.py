"""Regenerate both styled-session fixtures using Python with open-source PyMOL 3.1."""

from pathlib import Path

import pymol2
from pymol.cgo import SPHERE


with pymol2.PyMOL() as pymol:
    cmd = pymol.cmd
    cmd.pseudoatom("pair", name="C1", elem="C", pos=[1, 2, 3],
                   resn="LIG", resi="12A", chain="Q", b=17.5, q=0.75)
    cmd.pseudoatom("pair", name="O1", elem="O", pos=[2.25, 2, 3],
                   resn="LIG", resi="12A", chain="Q")
    cmd.bond("pair and name C1", "pair and name O1", order=2)
    cmd.create("pair", "pair", source_state=1, target_state=2)
    cmd.alter_state(2, "pair", "z=z+4")
    cmd.pseudoatom("marker", name="ZN", elem="Zn", pos=[3, 0, -1])
    cmd.pseudoatom("marker", name="N1", elem="N", pos=[3, 0, 1])
    cmd.bond("marker and name ZN", "marker and name N1")
    cmd.pseudoatom("disabled_object", name="F", elem="F", pos=[80, 90, 100])
    cmd.disable("disabled_object")
    cmd.pseudoatom("grouped_atom", name="Na", elem="Na", pos=[5, 5, 5])
    cmd.group("inner_group", "grouped_atom")
    cmd.group("outer_group", "inner_group")
    cmd.disable("outer_group")
    cmd.hide("everything")
    cmd.show("sticks", "pair")
    cmd.show("spheres", "marker")
    cmd.set_color("fixture_orange", [1.0, 0.5, 0.0])
    cmd.color("fixture_orange", "pair and name C1")
    cmd.color("red", "pair and name O1")
    cmd.color("blue", "marker")
    cmd.color("black", "marker and name N1")
    cmd.show("surface", "marker")
    cmd.show("mesh", "marker")
    cmd.set("mesh_color", "magenta", "marker")
    cmd.label("marker and name ZN", '"zinc"')
    cmd.distance("marker_span", "marker and name N1", "marker and name ZN")
    cmd.set("dash_color", "yellow", "marker_span")
    cmd.load_cgo([SPHERE, 0.0, 0.0, 0.0, 0.5], "skipped_graphics")
    cmd.bg_color("white")
    # Set camera depth and clipping explicitly so object creation cannot change the saved view.
    cmd.set_view((1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -50, 0, 0, 0, 40, 100, -20))
    cmd.turn("y", 30)
    cmd.frame(2)
    cmd.save(str(Path(__file__).with_name("styled-session.pse")))
    cmd.set("pse_binary_dump", 1)
    # Older sessions can have a pickled, zlib-compressed inner dictionary.
    cmd.set("session_compression", 1)
    cmd.save(str(Path(__file__).with_name("styled-session-packed.pse")))
