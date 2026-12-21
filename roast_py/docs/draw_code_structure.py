"""Draws roast_py's code structure as a left-to-right tree: what each part
of the pipeline does, and the function that does it.

    python docs/draw_code_structure.py            # from roast_py/

writes docs/code_structure.png, .pdf and .pptx (the slide is made of
ordinary PowerPoint shapes and connectors, so it can be edited). Needs
matplotlib and python-pptx. Edit TREE below when the code changes.
"""
from pathlib import Path as FilePath

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, PathPatch
from matplotlib.path import Path


def N(title, func, *children):
    return {"title": title, "func": func, "children": list(children)}


TREE = N("Simulate TES", "roast()",
    N("Set up the run", "roast()",
        N("Install tested packages", "dependencies.ensure_dependencies()"),
        N("Check the options", "options.resolve_recipe() / _electrodes() …"),
        N("Tag & log the simulation", "simulation_log.register_simulation()",
            N("Reuse a saved simulation?", "is_new_options()"),
            N("Write roastOptions & roastLog", "log_entry()"),
        ),
    ),
    N("Prepare the MRI", "roast()",
        N("Convert to RAS", "io.convert_to_ras()"),
        N("Resample to 1 mm (SPM)", "spm.resample_to_1mm()"),
        N("Zero-pad", "io.zero_pad()"),
        N("Align the T2 to the T1 (SPM)", "spm.realign_t2()"),
    ),
    N("Segmentation", "step 1",
        N("Multiaxial (default)", "segmentation.multiaxial.segment()",
            N("Reorient & crop the MRI", "preprocess_head_MRI()"),
            N("Load the 4 CNN models", "_load_models()"),
            N("Segment 3 views + consensus", "segment_MRI()"),
            N("Map to ROAST's 6 labels", "_remap_to_roast_labels()"),
        ),
        N("SPM", "spm.spm_segment()",
            N("Set up SPM + MATLAB Runtime", "spm.ensure_spm()",
                N("Install spm-python", "ensure_packages()"),
                N("Install MATLAB Runtime", "ensure_runtime()"),
            ),
            N("Run SPM Segment", "segment_batch() + run_job()",
                N("Run in a worker process", "spm.worker"),
            ),
            N("Warp the atlas masks", "rmask_volumes()",
                N("Sample through iy_ deformation", "sample_atlas_mask()"),
            ),
            N("Touch up (segTouchup)", "segmentation.touchup()",
                N("Smooth & binarize tissues", "binary_mask_generate()"),
                N("Patch GM, CSF, bone, holes", "patch_labels()"),
                N("Keep the largest pieces", "_keep_largest()"),
                N("Fill empty voxels", "touchup() loop"),
                N("Remove outside air", "imclose_box()"),
            ),
        ),
    ),
    N("Electrode placement", "steps 2–3",
        N("Find the head landmarks", "step 2",
            N("Register to MNI (Multiaxial)", "registration.run_niftyreg()",
                N("Affine registration", "reg_aladin (NiftyReg)"),
            ),
            N("Read SPM's registration", "registration.registration_from_seg8()"),
            N("Map atlas landmarks to head", "tpm_landmarks_to_subject()"),
        ),
        N("Sort: cap / neck / custom", "placement.classify_electrodes()"),
        N("Clean the scalp", "geometry.clean_scalp()"),
        N("Fit the EEG cap", "geometry.fit_cap_to_individual()",
            N("Read the cap layout", "load_cap_info()"),
            N("Measure nasion–inion arc", "_central_sagittal_arc_length()",
                N("Trace the head outline", "_matlab_edge()"),
                N("Fit a smoothing spline", "ncs2d_approx()"),
            ),
            N("Project onto the scalp", "project2closest_surface_points()"),
        ),
        N("Place neck electrodes", "place_neck_electrodes()"),
        N("Read custom locations", "options.read_custom_locations()"),
        N("Model electrodes & gel", "place_and_model_electrodes()",
            N("Scalp surface points", "mask2edge_point_cloud()"),
            N("Draw discs & rings", "shapes.draw_cylinder()"),
            N("Draw pads", "shapes.draw_cuboid()"),
        ),
        N("Make the masks", "generate_elec_mask()"),
    ),
    N("Meshing", "meshing.mesh_by_iso2mesh()",
        N("Set mesh options", "resolve_mesh_options()"),
        N("Run the CGAL mesher", "run_cgal_mesher()",
            N("Write labels as .inr", "save_inr()"),
            N("Run cgalmesh", "find_cgalmesh_binary()"),
            N("Read the mesh", "read_medit()"),
            N("Sort the mesh", "sort_mesh()"),
        ),
        N("Save the .msh", "save_msh()"),
    ),
    N("Solving", "fem.solve() + postprocess()",
        N("Prepare for getDP", "fem.prepare_for_getdp()",
            N("Electrode outer surfaces", "extract_electrode_outer_surface()"),
            N("Drop loose mesh pieces", "attached_to_electrodes()"),
        ),
        N("Write the .pro problem", "fem.write_pro_file()"),
        N("Run getDP", "fem.run_getdp()",
            N("Solve (MUMPS LU)", "getdp -solve EleSta_v"),
            N("Write the fields", "getdp -pos Map"),
        ),
        N("Read the solution", "fem.postprocess()",
            N("Parse the .pos files", "read_pos_node_table()"),
            N("Interpolate to voxels", "interpolate_to_grid()"),
        ),
        N("Save _v, _e, _emag .nii", "roast() step 6"),
    ),
    N("Visualization", "viz.review_res()",
        N("MRI slices", "view_mri()"),
        N("Segmentation slices", "view_seg()"),
        N("Electrodes in 3D", "view_electrodes()"),
        N("Voltage & E-field", "result_views()",
            N("Interactive slice viewer", "sliceshow()"),
        ),
    ),
)

# Colours: the four core steps saturated, supporting steps neutral.
PALETTE = {
    "Set up the run": ("#eef0f3", "#66707e"),
    "Prepare the MRI": ("#eef0f3", "#66707e"),
    "Segmentation": ("#e3eefb", "#2f6fb8"),
    "Electrode placement": ("#e2f4ec", "#1f8a5b"),
    "Meshing": ("#fdeedd", "#c46a12"),
    "Solving": ("#efe8f9", "#6b46b0"),
    "Visualization": ("#eef0f3", "#66707e"),
}
ROOT_COLORS = ("#22303f", "#22303f")


LEAF_PITCH = 0.47     # inches between leaves
BRANCH_GAP = 0.30     # extra space between top-level branches
BOX_H = 0.38
COL_W = [1.55, 2.25, 2.55, 2.55, 2.45]   # box width per depth
GAP_X = 0.55
MARGIN_L, MARGIN_T, MARGIN_B = 0.3, 1.05, 0.3
TITLE = "roast_py 0.1: code structure"
SUBTITLE = ("Each box: what this part does (bold) and the function that does it (monospace; module paths are "
            "relative to roast_py/). Calls flow left to right.")
TEXT, MUTED = "#1b2430", "#5b6573"

XS = [MARGIN_L]
for _w in COL_W[:-1]:
    XS.append(XS[-1] + _w + GAP_X)
WIDTH = XS[-1] + COL_W[-1] + 0.3


def layout(tree):
    """Leaves get consecutive slots, parents centre on their children.
    Sets each node's depth, branch and y (box centre, inches from the top);
    returns the page height."""
    cursor = [0.0]

    def walk(node, depth, branch):
        node["depth"], node["branch"] = depth, branch
        if not node["children"]:
            node["y"] = cursor[0]
            cursor[0] += LEAF_PITCH
        else:
            for k, child in enumerate(node["children"]):
                if depth == 0 and k > 0:
                    cursor[0] += BRANCH_GAP
                walk(child, depth + 1, child["title"] if depth == 0 else branch)
            node["y"] = (node["children"][0]["y"] + node["children"][-1]["y"]) / 2
        node["y_center"] = node["y"] + MARGIN_T + BOX_H / 2

    walk(tree, 0, None)
    return cursor[0] - LEAF_PITCH + MARGIN_T + MARGIN_B + BOX_H


def colors(node):
    return ROOT_COLORS if node["depth"] == 0 else PALETTE[node["branch"]]


def style(node):
    """(title colour, function colour, bold title?, title size in pt)."""
    d = node["depth"]
    if d == 0:
        return "#ffffff", "#cfd6df", True, 11
    if d == 1:
        return colors(node)[1], MUTED, True, 11
    return TEXT, MUTED, False, 9


def nodes(tree):
    yield tree
    for child in tree["children"]:
        yield from nodes(child)


def draw_matplotlib(tree, height, out_base):
    fig = plt.figure(figsize=(WIDTH, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH)
    ax.set_ylim(height, 0)
    ax.axis("off")
    font, mono = ["Inter", "DejaVu Sans"], ["DejaVu Sans Mono"]
    for node in nodes(tree):
        d, y = node["depth"], node["y_center"]
        x, w = XS[d], COL_W[d]
        for child in node["children"]:
            x0, cx, cy = x + w, XS[d + 1], child["y_center"]
            mid = (x0 + cx) / 2
            curve = Path([(x0, y), (mid, y), (mid, cy), (cx, cy)],
                         [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
            ax.add_patch(PathPatch(curve, fc="none", ec=colors(child)[1], lw=1.1, alpha=0.55))
        fill, edge = colors(node)
        ax.add_patch(FancyBboxPatch((x, y - BOX_H / 2), w, BOX_H, boxstyle="round,pad=0,rounding_size=0.07",
                                    fc=fill, ec=edge, lw=1.6 if d == 1 else 1.0, zorder=3))
        title_color, func_color, bold, size = style(node)
        ax.text(x + 0.09, y - 0.055, node["title"], ha="left", va="center", fontsize=size,
                fontweight="bold" if bold else "semibold", family=font, color=title_color, zorder=4)
        ax.text(x + 0.09, y + 0.105, node["func"], ha="left", va="center", fontsize=6.8,
                family=mono, color=func_color, zorder=4)
    ax.text(MARGIN_L, 0.38, TITLE, fontsize=17, fontweight="bold", family=font, color=TEXT, va="center")
    ax.text(MARGIN_L, 0.72, SUBTITLE, fontsize=9.5, family=font, color=MUTED, va="center")
    for ext, dpi in (("png", 170), ("pdf", None)):
        fig.savefig(f"{out_base}.{ext}", dpi=dpi, facecolor="white")
    plt.close(fig)


def draw_pptx(tree, height, path):
    """One slide of native shapes: a rounded box per node, joined by curved
    connectors glued to the boxes, so moving a box keeps its links."""
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
    from pptx.enum.text import MSO_ANCHOR, MSO_AUTO_SIZE, PP_ALIGN
    from pptx.oxml.ns import qn
    from pptx.util import Inches, Pt

    def rgb(hex_color):
        return RGBColor.from_string(hex_color.lstrip("#"))

    def plain(shape):
        # Drop the theme style: its effect reference adds a drop shadow.
        # Every colour and line is set explicitly instead.
        style = shape._element.find(qn("p:style"))
        if style is not None:
            shape._element.remove(style)

    def add_run(paragraph, text, size, color, bold=False, font="Arial"):
        paragraph.alignment = PP_ALIGN.LEFT
        run = paragraph.add_run()
        run.text = text
        run.font.size, run.font.bold, run.font.name = Pt(size), bold, font
        run.font.color.rgb = rgb(color)

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(WIDTH), Inches(height)
    slide = prs.slides.add_slide(prs.slide_layouts[6])  # blank

    for text, top, size, color, bold in ((TITLE, 0.18, 17, TEXT, True), (SUBTITLE, 0.56, 9.5, MUTED, False)):
        box = slide.shapes.add_textbox(Inches(MARGIN_L), Inches(top), Inches(WIDTH - 2 * MARGIN_L), Inches(0.36))
        box.text_frame.word_wrap = True
        add_run(box.text_frame.paragraphs[0], text, size, color, bold)

    shapes = {}
    for node in nodes(tree):
        d = node["depth"]
        fill, edge = colors(node)
        box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(XS[d]),
                                     Inches(node["y_center"] - BOX_H / 2), Inches(COL_W[d]), Inches(BOX_H))
        box.name = node["title"]
        box.adjustments[0] = 0.07 / BOX_H
        box.fill.solid()
        box.fill.fore_color.rgb = rgb(fill)
        box.line.color.rgb = rgb(edge)
        box.line.width = Pt(1.6 if d == 1 else 1.0)
        plain(box)
        tf = box.text_frame
        tf.word_wrap, tf.auto_size, tf.vertical_anchor = False, MSO_AUTO_SIZE.NONE, MSO_ANCHOR.MIDDLE
        tf.margin_left, tf.margin_right = Inches(0.09), Inches(0.05)
        tf.margin_top = tf.margin_bottom = Inches(0.01)
        title_color, func_color, bold, size = style(node)
        add_run(tf.paragraphs[0], node["title"], size, title_color, bold)
        add_run(tf.add_paragraph(), node["func"], 6.8, func_color, font="Consolas")
        shapes[id(node)] = box

    tree_xml = slide.shapes._spTree
    for node in nodes(tree):
        for child in node["children"]:
            line = slide.shapes.add_connector(MSO_CONNECTOR.CURVE, 0, 0, Inches(1), Inches(1))
            line.begin_connect(shapes[id(node)], 3)   # right side
            line.end_connect(shapes[id(child)], 1)    # left side
            line.line.color.rgb = rgb(colors(child)[1])
            line.line.width = Pt(1.1)
            plain(line)
            tree_xml.remove(line._element)            # behind the boxes
            tree_xml.insert(2, line._element)
    prs.save(path)


if __name__ == "__main__":
    here = FilePath(__file__).resolve().parent
    height = layout(TREE)
    draw_matplotlib(TREE, height, here / "code_structure")
    draw_pptx(TREE, height, here / "code_structure.pptx")
    print(f"wrote {here}/code_structure.png, .pdf, .pptx ({WIDTH:.1f} x {height:.1f} in)")
