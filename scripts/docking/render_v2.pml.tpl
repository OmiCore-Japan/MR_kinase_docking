# MR-kinase complex, v2: physical interactions drawn and typed.
# NOTE: no semicolons anywhere in this file, comments included - PyMOL splits
# commands on them and executes the fragment after the semicolon.
reinitialize
load {RECEPTOR}, rec
load {LIGAND}, lig
hide everything
remove solvent

select pocket, byres (rec within 7.5 of lig)
select keyres, rec and resi {KEY_RESI}
select labres, rec and resi {LABEL_RESI}
select gk,     rec and resi {GK_RESI}
select hinge,  rec and resi {HINGE_RESI}
select dfg,    rec and resi {DFG_RESI}
select katlys, rec and resi {LYS_RESI}

# --- context -----------------------------------------------------------------
show cartoon, rec
set cartoon_transparency, 0.80
set cartoon_side_chain_helper, 1
color grey80, rec

show surface, pocket
set transparency, 0.60
set surface_quality, 1
set two_sided_lighting, on
set surface_mode, 3
set transparency_mode, 2
color palecyan, pocket
color salmon,    gk
color palegreen, hinge
color lightpink, dfg
color paleyellow, katlys

show sticks, keyres and sidechain
show sticks, keyres and name CA
set stick_radius, 0.13, keyres
color grey45,     keyres and elem C
color firebrick,  gk and elem C
color forest,     hinge and elem C
color purple,     dfg and elem C
color olive,      katlys and elem C
hide sticks, hydro

show sticks, lig
set stick_radius, 0.23, lig
color {LIGCOLOR}, lig and elem C
util.cnc lig
hide sticks, lig and hydro
hide everything, hydro

# --- typed interactions -------------------------------------------------------
# each class gets its own colour and dash style, so the reader can tell a
# hydrogen bond from a pi-cation from a mere hydrophobic approach
{INTERACTIONS}

set dash_round_ends, 0
set label_size, 15
set label_color, black
set label_outline_color, white
set label_position, (0, 1.7, 2.1)
set label_font_id, 7
label labres and name CA, "%s%s" % (resn, resi)

bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
set specular, 0.12
set ambient, 0.38
set direct, 0.48
set reflect, 0.22
set depth_cue, 0
set field_of_view, 20

orient lig
zoom lig, {ZOOM}
turn x, {TURNX}
turn y, {TURNY}
ray {W}, {H}
png {PNG}, dpi=400
