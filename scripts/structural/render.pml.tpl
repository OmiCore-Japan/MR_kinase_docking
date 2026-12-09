# MR-kinase complex scene.
# NOTE: no semicolons anywhere in this file, comments included - PyMOL splits
# commands on them and executes the fragment after the semicolon.
# NOTE: the receptor PDB must come from scripts/mol2_to_pdb.py, not Open Babel,
# which renumbers residues 1..N and silently empties every resi selection.
reinitialize
load {RECEPTOR}, rec
load {LIGAND}, lig
hide everything
remove solvent
remove hydrogens

select pocket, byres (rec within 7.5 of lig)
select keyres, rec and resi {KEY_RESI}
select labres, rec and resi {LABEL_RESI}
select gk,     rec and resi {GK_RESI}
select hinge,  rec and resi {HINGE_RESI}
select dfg,    rec and resi {DFG_RESI}
select katlys, rec and resi {LYS_RESI}

print "SELCOUNT keyres", cmd.count_atoms("keyres"), "labres", cmd.count_atoms("labres")

# --- context: thin cartoon of the whole kinase domain ------------------------
show cartoon, rec
set cartoon_transparency, 0.85
set cartoon_side_chain_helper, 1
color grey80, rec

# --- the binding pocket as a surface -----------------------------------------
show surface, pocket
set transparency, 0.58
set surface_quality, 1
set two_sided_lighting, on
# surface_mode 3 draws sticks that sit INSIDE the surface, otherwise the ligand
# is swallowed by the pocket surface it is bound in
set surface_mode, 3
set transparency_mode, 2
color palecyan, pocket
color salmon,    gk
color palegreen, hinge
color lightpink, dfg
color paleyellow, katlys

# --- key residues as sticks ---------------------------------------------------
show sticks, keyres and sidechain
show sticks, keyres and name CA
set stick_radius, 0.14, keyres
color grey40,     keyres and elem C
color firebrick,  gk and elem C
color forest,     hinge and elem C
color purple,     dfg and elem C
color olive,      katlys and elem C

# --- ligand -------------------------------------------------------------------
show sticks, lig
set stick_radius, 0.24, lig
color {LIGCOLOR}, lig and elem C
util.cnc lig

# --- polar contacts -----------------------------------------------------------
distance polar, (lig and (elem N+O)), (rec and (elem N+O)), 3.5, mode=2
set dash_color, black
set dash_width, 2.8
set dash_gap, 0.3
hide labels, polar

# --- a small number of labels, on landmarks only ------------------------------
set label_size, 16
set label_color, black
set label_outline_color, white
set label_position, (0, 1.8, 2.2)
set label_font_id, 7
label labres and name CA, "%s%s" % (resn, resi)

bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
set specular, 0.15
set ambient, 0.34
set direct, 0.5
set reflect, 0.28
set depth_cue, 0
set field_of_view, 20

orient lig
zoom lig, {ZOOM}
turn x, {TURNX}
turn y, {TURNY}
ray {W}, {H}
png {PNG}, dpi=400
