import pymol2
with pymol2.PyMOL() as p:
    cmd = p.cmd
    cmd.load("data/structures/830C.pdb", "s")
    cmd.hide("everything")
    cmd.show("cartoon", "s")
    cmd.png("results/figs/_pymol_test.png", width=800, height=600, dpi=150, ray=1)
print("ok")
