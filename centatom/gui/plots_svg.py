"""Extract real CentAtom pipeline data for the interactive Arial SVG studio and export editable SVG/PDF/PNG/TIFF/XLSX."""

from __future__ import annotations

import base64
from collections import Counter, defaultdict
import io
import json
from pathlib import Path
import re
import struct
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape as xml_escape
import zipfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
import matplotlib.patches as mpatches
import numpy as np

from ..io_utils import _nat_key, normalize_chrom_name, read_scan_profiles, read_tsv
from ..plot import _binned_atoms, _center_edge, _fraction, _weighted_quantile
from ..plot_manuscript import DJC_UPPER_EDGES, _reference_spans, divergence_stacks


def _safe_float(val, default=0.0):
    try:
        if val is None or val == "":
            return default
        out = float(val)
        return out if np.isfinite(out) else default
    except (TypeError, ValueError):
        return default


def _safe_int(val, default=0):
    try:
        if val is None or val == "":
            return default
        return int(float(val))
    except (TypeError, ValueError):
        return default


def _parse_color_and_alpha(color_str, opacity_str=None):
    alpha = _safe_float(opacity_str, 1.0) if opacity_str is not None else 1.0
    if not color_str or color_str == "none":
        return None, 0.0
    color_str = color_str.strip()
    if color_str.startswith("#") and len(color_str) in (4, 7):
        return color_str, alpha
    m = re.match(r"rgba?\(([^)]+)\)", color_str)
    if m:
        parts = [p.strip() for p in m.group(1).split(",")]
        if len(parts) >= 3:
            r, g, b = (int(float(parts[i])) / 255.0 for i in range(3))
            if len(parts) >= 4:
                alpha *= _safe_float(parts[3], 1.0)
            return (r, g, b), alpha
    return "#0f172a", alpha


def _parse_svg_transform(transform_attr: str):
    tx, ty, rot_deg = 0.0, 0.0, 0.0
    if not transform_attr:
        return tx, ty, rot_deg
    for m in re.finditer(r"translate\(\s*([-\d.]+)(?:[\s,]+([-\d.]+))?\s*\)", transform_attr):
        tx += _safe_float(m.group(1), 0.0)
        ty += _safe_float(m.group(2), 0.0)
    m_rot = re.search(r"rotate\(\s*([-\d.]+)", transform_attr)
    if m_rot:
        rot_deg = _safe_float(m_rot.group(1), 0.0)
    return tx, ty, rot_deg


def _svg_path_to_mpl(d_attr: str, dx: float, dy: float, height: float):
    tokens = re.findall(r"[MLQZCmlqzc]|[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", d_attr or "")
    verts = []
    codes = []
    i = 0
    cmd = None
    while i < len(tokens):
        tok = tokens[i]
        if re.match(r"^[MLQZCmlqzc]$", tok):
            cmd = tok.upper()
            i += 1
            if cmd == "Z":
                verts.append((0.0, 0.0))
                codes.append(MplPath.CLOSEPOLY)
                cmd = None
            continue
        if cmd in ("M", "L") and i + 1 < len(tokens):
            x = float(tokens[i]) + dx
            y = height - (float(tokens[i + 1]) + dy)
            verts.append((x, y))
            codes.append(MplPath.MOVETO if cmd == "M" else MplPath.LINETO)
            if cmd == "M":
                cmd = "L"
            i += 2
        elif cmd == "Q" and i + 3 < len(tokens):
            cx = float(tokens[i]) + dx
            cy = height - (float(tokens[i + 1]) + dy)
            x = float(tokens[i + 2]) + dx
            y = height - (float(tokens[i + 3]) + dy)
            verts.append((cx, cy))
            codes.append(MplPath.CURVE3)
            verts.append((x, y))
            codes.append(MplPath.CURVE3)
            i += 4
        elif cmd == "C" and i + 5 < len(tokens):
            c1x = float(tokens[i]) + dx
            c1y = height - (float(tokens[i + 1]) + dy)
            c2x = float(tokens[i + 2]) + dx
            c2y = height - (float(tokens[i + 3]) + dy)
            x = float(tokens[i + 4]) + dx
            y = height - (float(tokens[i + 5]) + dy)
            verts.extend([(c1x, c1y), (c2x, c2y), (x, y)])
            codes.extend([MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
            i += 6
        else:
            i += 1
    if not verts:
        return None
    return MplPath(verts, codes)


def _encode_rgb_tiff_bytes(rgb_array: np.ndarray, dpi: int = 300) -> bytes:
    """Write a baseline uncompressed RGB TIFF with 300-DPI resolution tags using pure stdlib."""
    h, w, _ = rgb_array.shape
    raw_rgb = np.ascontiguousarray(rgb_array, dtype=np.uint8).tobytes()
    n_tags = 13
    ifd_offset = 8
    ifd_size = 2 + n_tags * 12 + 4
    extra_offset = ifd_offset + ifd_size
    # Extra values: BitsPerSample (6 bytes: 8,8,8), XResolution (8 bytes), YResolution (8 bytes) -> 22 bytes
    bps_offset = extra_offset
    xres_offset = bps_offset + 6
    yres_offset = xres_offset + 8
    strip_offset = yres_offset + 8

    header = bytearray()
    header.extend(b"II")
    header.extend(struct.pack("<HI", 42, ifd_offset))
    header.extend(struct.pack("<H", n_tags))

    def add_tag(tag, ttype, count, value):
        header.extend(struct.pack("<HHI", tag, ttype, count))
        if ttype == 3 and count == 1:
            header.extend(struct.pack("<HH", value, 0))
        else:
            header.extend(struct.pack("<I", value))

    add_tag(256, 4, 1, w)               # ImageWidth
    add_tag(257, 4, 1, h)               # ImageLength
    add_tag(258, 3, 3, bps_offset)      # BitsPerSample
    add_tag(259, 3, 1, 1)               # Compression = None
    add_tag(262, 3, 1, 2)               # PhotometricInterpretation = RGB
    add_tag(273, 4, 1, strip_offset)    # StripOffsets
    add_tag(277, 3, 1, 3)               # SamplesPerPixel = 3
    add_tag(278, 4, 1, h)               # RowsPerStrip
    add_tag(279, 4, 1, len(raw_rgb))    # StripByteCounts
    add_tag(282, 5, 1, xres_offset)     # XResolution
    add_tag(283, 5, 1, yres_offset)     # YResolution
    add_tag(284, 3, 1, 1)               # PlanarConfiguration = Chunky
    add_tag(296, 3, 1, 2)               # ResolutionUnit = Inch
    header.extend(struct.pack("<I", 0)) # Next IFD = 0

    header.extend(struct.pack("<HHH", 8, 8, 8))
    header.extend(struct.pack("<II", dpi, 1))
    header.extend(struct.pack("<II", dpi, 1))
    return bytes(header) + raw_rgb


def render_svg_to_format(svg_markup: str, fmt: str, dpi: int = 300) -> bytes:
    """Convert studio SVG markup (preserving dragged offsets & edited Arial text) to SVG, Type-42 PDF, PNG, or TIFF."""
    fmt = fmt.lower().strip(".")
    if fmt == "svg":
        text = svg_markup.strip()
        if not text.startswith("<?xml"):
            text = '<?xml version="1.0" encoding="UTF-8"?>\n' + text
        return text.encode("utf-8")

    root = ET.fromstring(svg_markup)
    vb = root.attrib.get("viewBox", "0 0 700 320").split()
    vb_w = _safe_float(vb[2], 700.0) if len(vb) >= 4 else 700.0
    vb_h = _safe_float(vb[3], 320.0) if len(vb) >= 4 else 320.0

    # 100 px per inch at base coordinate scale -> 7.0 x 3.2 inches, Arial editable Type-42 PDF
    rc = {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
    }
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(vb_w / 100.0, vb_h / 100.0), dpi=dpi, facecolor="white")
        ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
        ax.set_xlim(0.0, vb_w)
        ax.set_ylim(0.0, vb_h)
        ax.axis("off")

        def walk(node, dx=0.0, dy=0.0):
            tx, ty, rot = _parse_svg_transform(node.attrib.get("transform", ""))
            nx, ny = dx + tx, dy + ty
            tag = node.tag.split("}")[-1]

            if tag == "rect":
                x = _safe_float(node.attrib.get("x"), 0.0) + nx
                y_top = _safe_float(node.attrib.get("y"), 0.0) + ny
                w = _safe_float(node.attrib.get("width"), 0.0)
                h = _safe_float(node.attrib.get("height"), 0.0)
                rx = _safe_float(node.attrib.get("rx"), 0.0)
                fc, fa = _parse_color_and_alpha(node.attrib.get("fill", "#000000"), node.attrib.get("opacity"))
                ec, ea = _parse_color_and_alpha(node.attrib.get("stroke", "none"), node.attrib.get("opacity"))
                lw = _safe_float(node.attrib.get("stroke-width"), 1.0) * 0.75
                y_bot = vb_h - (y_top + h)
                if rx > 0:
                    patch = mpatches.FancyBboxPatch(
                        (x, y_bot), w, h,
                        boxstyle=mpatches.BoxStyle("Round", pad=0.0, rounding_size=rx),
                        facecolor=fc if fc else "none",
                        edgecolor=ec if ec else "none",
                        linewidth=lw if ec else 0.0,
                        alpha=fa if fc else ea,
                    )
                else:
                    patch = mpatches.Rectangle(
                        (x, y_bot), w, h,
                        facecolor=fc if fc else "none",
                        edgecolor=ec if ec else "none",
                        linewidth=lw if ec else 0.0,
                        alpha=fa if fc else ea,
                    )
                ax.add_patch(patch)

            elif tag == "line":
                x1 = _safe_float(node.attrib.get("x1"), 0.0) + nx
                y1 = vb_h - (_safe_float(node.attrib.get("y1"), 0.0) + ny)
                x2 = _safe_float(node.attrib.get("x2"), 0.0) + nx
                y2 = vb_h - (_safe_float(node.attrib.get("y2"), 0.0) + ny)
                sc, sa = _parse_color_and_alpha(node.attrib.get("stroke", "#000000"), node.attrib.get("opacity"))
                lw = _safe_float(node.attrib.get("stroke-width"), 1.0) * 0.75
                ls = "--" if node.attrib.get("stroke-dasharray") else "-"
                if sc:
                    ax.plot([x1, x2], [y1, y2], color=sc, alpha=sa, linewidth=lw, linestyle=ls, solid_capstyle="round")

            elif tag in ("polyline", "polygon"):
                pts_raw = re.findall(r"[-+]?\d*\.?\d+", node.attrib.get("points", ""))
                coords = [
                    (float(pts_raw[k]) + nx, vb_h - (float(pts_raw[k + 1]) + ny))
                    for k in range(0, len(pts_raw) - 1, 2)
                ]
                if coords:
                    fc, fa = _parse_color_and_alpha(node.attrib.get("fill", "none" if tag == "polyline" else "#000000"),
                                                    node.attrib.get("opacity"))
                    ec, ea = _parse_color_and_alpha(node.attrib.get("stroke", "none"), node.attrib.get("opacity"))
                    lw = _safe_float(node.attrib.get("stroke-width"), 1.0) * 0.75
                    if tag == "polygon":
                        poly = mpatches.Polygon(
                            coords, closed=True,
                            facecolor=fc if fc else "none",
                            edgecolor=ec if ec else "none",
                            linewidth=lw if ec else 0.0,
                            alpha=fa if fc else ea,
                        )
                        ax.add_patch(poly)
                    elif ec:
                        xs, ys = zip(*coords)
                        ax.plot(xs, ys, color=ec, alpha=ea, linewidth=lw)

            elif tag == "circle":
                cx = _safe_float(node.attrib.get("cx"), 0.0) + nx
                cy = vb_h - (_safe_float(node.attrib.get("cy"), 0.0) + ny)
                r = _safe_float(node.attrib.get("r"), 2.0)
                fc, fa = _parse_color_and_alpha(
                    node.attrib.get("fill", "#000000"),
                    node.attrib.get("fill-opacity") or node.attrib.get("opacity"),
                )
                ec, ea = _parse_color_and_alpha(
                    node.attrib.get("stroke", "none"),
                    node.attrib.get("stroke-opacity") or node.attrib.get("opacity"),
                )
                lw = _safe_float(node.attrib.get("stroke-width"), 0.6) * 0.75
                circ = mpatches.Circle(
                    (cx, cy), r,
                    facecolor=fc if fc else "none",
                    edgecolor=ec if ec else "none",
                    linewidth=lw if ec else 0.0,
                    alpha=fa if fc else ea,
                )
                ax.add_patch(circ)

            elif tag == "path":
                mpath = _svg_path_to_mpl(node.attrib.get("d", ""), nx, ny, vb_h)
                if mpath is not None:
                    fc, fa = _parse_color_and_alpha(node.attrib.get("fill", "none"), node.attrib.get("opacity"))
                    ec, ea = _parse_color_and_alpha(node.attrib.get("stroke", "none"), node.attrib.get("opacity"))
                    lw = _safe_float(node.attrib.get("stroke-width"), 1.5) * 0.75
                    ls = "--" if node.attrib.get("stroke-dasharray") else "-"
                    patch = mpatches.PathPatch(
                        mpath,
                        facecolor=fc if fc else "none",
                        edgecolor=ec if ec else "none",
                        linewidth=lw if ec else 0.0,
                        linestyle=ls,
                        alpha=fa if fc else ea,
                    )
                    ax.add_patch(patch)

            elif tag == "image":
                href = (
                    node.attrib.get("href")
                    or node.attrib.get("{http://www.w3.org/1999/xlink}href")
                    or ""
                )
                if href.startswith("data:image/png;base64,"):
                    x = _safe_float(node.attrib.get("x"), 0.0) + nx
                    y_top = _safe_float(node.attrib.get("y"), 0.0) + ny
                    w = _safe_float(node.attrib.get("width"), 0.0)
                    h = _safe_float(node.attrib.get("height"), 0.0)
                    y_bot = vb_h - (y_top + h)
                    try:
                        raw_png = base64.b64decode(href.split(",", 1)[1])
                        img_arr = plt.imread(io.BytesIO(raw_png), format="png")
                        ax.imshow(
                            img_arr,
                            extent=(x, x + w, y_bot, y_bot + h),
                            aspect="auto",
                            interpolation="nearest",
                        )
                        ax.set_xlim(0.0, vb_w)
                        ax.set_ylim(0.0, vb_h)
                    except Exception:
                        pass

            elif tag == "text":
                content = "".join(node.itertext())
                if content:
                    x = _safe_float(node.attrib.get("x"), 0.0) + nx
                    y = vb_h - (_safe_float(node.attrib.get("y"), 0.0) + ny)
                    fsize = _safe_float(node.attrib.get("font-size", "11").replace("px", ""), 11.0) * 0.75
                    fweight = node.attrib.get("font-weight", "normal")
                    anchor = node.attrib.get("text-anchor", "start")
                    ha = {"start": "left", "middle": "center", "end": "right"}.get(anchor, "left")
                    fc, fa = _parse_color_and_alpha(node.attrib.get("fill", "#0f172a"), node.attrib.get("opacity"))
                    rotation = -rot if rot else 0.0
                    ax.text(
                        x, y, content,
                        fontsize=fsize,
                        fontweight=fweight,
                        color=fc or "#0f172a",
                        alpha=fa,
                        ha=ha,
                        va="baseline",
                        rotation=rotation,
                    )

            for child in node:
                walk(child, nx, ny)

        walk(root, 0.0, 0.0)

        buf = io.BytesIO()
        if fmt == "pdf":
            fig.savefig(buf, format="pdf")
            plt.close(fig)
            return buf.getvalue()
        if fmt == "png":
            fig.savefig(buf, format="png", dpi=dpi, facecolor="white")
            plt.close(fig)
            return buf.getvalue()
        if fmt in ("tiff", "tif"):
            fig.canvas.draw()
            rgba = np.asarray(fig.canvas.buffer_rgba())
            rgb = rgba[:, :, :3].copy()
            plt.close(fig)
            try:
                from PIL import Image

                im = Image.fromarray(rgb, mode="RGB")
                im.save(buf, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
                return buf.getvalue()
            except Exception:
                return _encode_rgb_tiff_bytes(rgb, dpi=dpi)
        plt.close(fig)
        raise ValueError(f"Unsupported figure format: {fmt}")


def write_summary_xlsx(rows: list[dict], xlsx_path: Path) -> Path:
    """Write a valid Excel .xlsx workbook using pure Python stdlib (zero openpyxl requirement)."""
    xlsx_path = Path(xlsx_path)
    xlsx_path.parent.mkdir(parents=True, exist_ok=True)
    headers = list(rows[0].keys()) if rows else [
        "sample", "chrom", "chrom_length_mb", "start0", "end0", "core_size_mb",
        "branch", "sat_pct", "rep_pct", "median_div_jc",
    ]

    def col_letter(idx: int) -> str:
        out = ""
        idx += 1
        while idx > 0:
            idx, rem = divmod(idx - 1, 26)
            out = chr(65 + rem) + out
        return out

    sheet_rows = []
    all_rows = [headers] + [[r.get(h, "") for h in headers] for r in rows]
    for r_idx, r_vals in enumerate(all_rows, 1):
        cells = []
        for c_idx, val in enumerate(r_vals):
            ref = f"{col_letter(c_idx)}{r_idx}"
            if r_idx > 1 and isinstance(val, (int, float)) and not isinstance(val, bool) and np.isfinite(val):
                cells.append(f'<c r="{ref}"><v>{val}</v></c>')
            else:
                text = xml_escape(str(val))
                cells.append(f'<c r="{ref}" t="inlineStr"><is><t>{text}</t></is></c>')
        sheet_rows.append(f'<row r="{r_idx}">{"".join(cells)}</row>')

    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheetData>{"".join(sheet_rows)}</sheetData>'
        "</worksheet>"
    )
    workbook_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        '<sheets><sheet name="CentAtom_Summary" sheetId="1" r:id="rId1"/></sheets>'
        "</workbook>"
    )
    wb_rels_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
        'Target="worksheets/sheet1.xml"/>'
        "</Relationships>"
    )
    root_rels_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
        'Target="xl/workbook.xml"/>'
        "</Relationships>"
    )
    content_types_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/xl/workbook.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        '<Override PartName="/xl/worksheets/sheet1.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        "</Types>"
    )

    with zipfile.ZipFile(xlsx_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types_xml)
        zf.writestr("_rels/.rels", root_rels_xml)
        zf.writestr("xl/workbook.xml", workbook_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", wb_rels_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)
    return xlsx_path


def _rank_clusters(atoms: list[dict]) -> dict[str, int]:
    mass = {"SAT": Counter(), "REP": Counter()}
    for a in atoms:
        mass[a["channel"]][a["cluster"] or a["channel"]] += a["bp"]
    return {
        cls: offset + min(i, 2)
        for channel, offset in (("SAT", 0), ("REP", 3))
        for i, (cls, _) in enumerate(mass[channel].most_common())
    }


def _compress_barcode_segments(
    atoms: list[dict],
    span_start: int,
    span_end: int,
    coord_denom: float,
    coord_origin: int,
    n_bins: int = 340,
    rank_map: dict[str, int] | None = None,
) -> list[dict]:
    """Use the dominant channel by overlapping bp, then its largest subfamily."""
    span = max(1, span_end - span_start)
    denom = max(1.0, float(coord_denom))
    if not atoms:
        return []
    if len(atoms) <= n_bins:
        segs = []
        for a in atoms:
            s0 = max(span_start, a["start0"])
            s1 = min(span_end, a["end0"])
            if s1 > s0:
                cls = a["cluster"] or a["channel"]
                slot = rank_map.get(cls, 0 if a["channel"] == "SAT" else 3) if rank_map else (0 if a["channel"] == "SAT" else 3)
                segs.append({
                    "u0": round((s0 - coord_origin) / denom, 4),
                    "u1": round((s1 - coord_origin) / denom, 4),
                    "ch": a["channel"],
                    "slot": slot,
                })
        return segs

    bin_w = span / n_bins
    bin_sat = np.zeros(n_bins, dtype=np.float64)
    bin_rep = np.zeros(n_bins, dtype=np.float64)
    bin_cls: list[Counter] = [Counter() for _ in range(n_bins)]

    for a in atoms:
        a0 = max(span_start, a["start0"])
        a1 = min(span_end, a["end0"])
        if a1 <= a0:
            continue
        cls = a["cluster"] or a["channel"]
        b_lo = max(0, min(n_bins - 1, int((a0 - span_start) / bin_w)))
        b_hi = max(0, min(n_bins - 1, int(np.ceil((a1 - span_start) / bin_w)) - 1))
        for b in range(b_lo, b_hi + 1):
            p0 = span_start + b * bin_w
            p1 = p0 + bin_w
            ov = max(0.0, min(p1, a1) - max(p0, a0))
            if ov > 0:
                if a["channel"] == "SAT":
                    bin_sat[b] += ov
                else:
                    bin_rep[b] += ov
                bin_cls[b][(a["channel"], cls)] += ov

    raw_bins = []
    for b in range(n_bins):
        tot = bin_sat[b] + bin_rep[b]
        if tot <= 0:
            raw_bins.append(None)
            continue
        chosen_ch = "REP" if bin_rep[b] > bin_sat[b] else "SAT"
        candidates = {cls: w for (ch, cls), w in bin_cls[b].items() if ch == chosen_ch}
        best_cls = max(candidates, key=candidates.get)
        slot = rank_map.get(best_cls, 0 if chosen_ch == "SAT" else 3) if rank_map else (0 if chosen_ch == "SAT" else 3)
        p0 = span_start + b * bin_w
        p1 = p0 + bin_w
        raw_bins.append({
            "u0": (p0 - coord_origin) / denom,
            "u1": (p1 - coord_origin) / denom,
            "ch": chosen_ch,
            "slot": slot,
        })

    merged = []
    for item in raw_bins:
        if item is None:
            continue
        if (
            merged
            and merged[-1]["ch"] == item["ch"]
            and merged[-1]["slot"] == item["slot"]
            and abs(merged[-1]["u1"] - item["u0"]) < 1e-4
        ):
            merged[-1]["u1"] = item["u1"]
        else:
            merged.append(dict(item))
    for seg in merged:
        seg["u0"] = round(seg["u0"], 4)
        seg["u1"] = round(seg["u1"], 4)
    return merged


def _build_div_hist_entry(atoms, chrom_id, label, rank_map=None):
    total_bp = sum(a["bp"] for a in atoms)
    scale = 1000 if total_bp < 1_500_000 else 1_000_000
    ranks = rank_map or {}

    def layer(a):
        offset = 0 if a["channel"] == "SAT" else 3
        primary = ranks.get(a["cluster"] or a["channel"], offset) == offset
        return (0 if offset == 0 else 2) + int(not primary)

    stacks = divergence_stacks(((a["bp"], a["div_jc"], layer(a)) for a in atoms), 4)
    young_bp = sum(a["bp"] for a in atoms if a["div_jc"] <= 0.03)
    return {
        "chrom": chrom_id, "label": label,
        "unit": "kb" if scale == 1000 else "Mb",
        "n_bins": stacks.shape[1], "overflow_from": DJC_UPPER_EDGES[-1],
        "total_bp": total_bp,
        **{name: (bins / scale).tolist() for name, bins in zip(
            ("sat1_bins", "sat2_bins", "rep1_bins", "rep2_bins"), stacks)},
        "sat_bins": (stacks[:2].sum(axis=0) / scale).tolist(),
        "rep_bins": (stacks[2:].sum(axis=0) / scale).tolist(),
        "young_pct": round(young_bp / total_bp * 100, 1) if total_bp else None,
        "median_djc": float(_weighted_quantile(
            [a["div_jc"] for a in atoms], [a["bp"] for a in atoms], 0.5)) if total_bp else None,
    }


def _build_onion_entry(rows_subset, per_core_bins, chrom_id, label):
    """Use the CLI overlap matrices and complete per-core pairs for the centre/edge summary."""
    values = [per_core_bins[r["sample"], r["chrom"]] for r in rows_subset]
    result = {"chrom": chrom_id, "label": label, "n_cores": len(values), "center_edge": {}}
    for index, channel in enumerate(("SAT", "REP", "all")):
        if channel == "all":
            series = [(a.sum(axis=(0, 1)), d.sum(axis=0)) for a, d in values]
        else:
            series = [(a[index].sum(axis=0), d[index]) for a, d in values]
        pairs = np.array([_center_edge(d, m) for m, d in series])
        paired = pairs[np.isfinite(pairs).all(axis=1)]
        if len(paired):
            center, edge = np.median(paired, axis=0)
            delta = np.median(paired[:, 0] - paired[:, 1])
        elif len(values) == 1:
            # A single core may have coverage on just one side, as in the CLI TSV.
            center, edge = pairs[0]
            delta = center - edge
        else:
            center = edge = delta = np.nan
        result["center_edge"][channel] = {
            "center_dJC": float(center) if np.isfinite(center) else None,
            "edge_dJC": float(edge) if np.isfinite(edge) else None,
            "center_minus_edge_dJC": float(delta) if np.isfinite(delta) else None,
            "n": len(paired),
        }
        if channel == "all":
            continue
        prefix = channel.lower()
        means = np.stack([_fraction(d, m) for m, d in series])
        covered = np.isfinite(means).any(axis=0)
        quantiles = np.full((3, 20), np.nan)
        if covered.any():
            quantiles[:, covered] = np.nanquantile(means[:, covered], [0.25, 0.5, 0.75], axis=0)
        for suffix, arr in zip(("_q25", "_grad", "_q75"), quantiles):
            result[prefix + suffix] = [float(x) if np.isfinite(x) else None for x in arr]

    ages = sum(a for a, _ in values)
    total = ages.sum(axis=(0, 1))
    for key, mass in zip(("young_pct", "mid_pct", "old_pct"), ages.sum(axis=0)):
        result[key] = [round(float(100 * m / t), 1) if t else 0 for m, t in zip(mass, total)]
    result["sat_share"] = [round(float(100 * m / t), 1) if t else None for m, t in zip(ages[0].sum(axis=0), total)]
    result["max_djc"] = max((x for ch in ("sat", "rep") for x in result[ch + "_q75"] if x is not None), default=0.08)
    return result


def _collect_cli_figures(plot_dir: Path, summary_rows: list[dict], multi_sample: bool) -> dict:
    """Index preview stems and include unrendered loci beyond the CLI representative set."""
    result = {"locus_portrait": [], "spacing_spec": [], "synteny_pan": [], "signal_overview": []}
    if not plot_dir.is_dir():
        return result

    formats = ["png", "pdf", "svg"]
    ordered = sorted(summary_rows, key=lambda r: (_nat_key(r["chrom"]), _nat_key(r["sample"])))
    for row in ordered:
        sample, chrom = row["sample"], row["chrom"]
        stem = f"locus_portraits/portrait_{sample}_{chrom}"
        if (plot_dir / f"{stem}.png").is_file() or len(ordered) > 12:
            result["locus_portrait"].append({
                "label": f"{sample} · {chrom}" if multi_sample else chrom,
                "stem": stem, "sample": sample, "chrom": chrom, "formats": formats,
            })
    if (plot_dir / "fig6b_monomer_periodicity.png").is_file():
        result["spacing_spec"].append({
            "label": "All cores", "stem": "fig6b_monomer_periodicity", "formats": formats,
        })
    for path in sorted(plot_dir.glob("fig6c_signal_track_overview*.png"), key=lambda p: _nat_key(p.stem)):
        match = re.fullmatch(r"fig6c_signal_track_overview(?:_p(\d+))?", path.stem)
        if match and path.is_file():
            result["signal_overview"].append({
                "label": f"Page {match[1]}" if match[1] else "All cores", "stem": path.stem, "formats": formats,
            })
    if multi_sample:
        for chrom in dict.fromkeys(r["chrom"] for r in ordered):
            stem = f"pangenome_synteny/synteny_{chrom}"
            if (plot_dir / f"{stem}.png").is_file():
                result["synteny_pan"].append({"label": chrom, "chrom": chrom, "stem": stem, "formats": formats})
    return result


def _sample_scan(profile, chrom_bp):
    """Keep both traces' local extrema in genomic order, including the two terminal windows."""
    xs = [(int(p["start0"]) + int(p["end0"])) / 2 for p in profile]
    red = [_safe_float(p.get("redundancy")) for p in profile]
    signal = [_safe_float(next((p[key] for key in ("active_score", "score", "smoothed_score")
                                if p.get(key) not in (None, "")), None)) for p in profile]
    indices = range(len(profile))
    if len(profile) > 318:
        bins = defaultdict(list)
        for i, x in enumerate(xs):
            bins[int(x * 79 / chrom_bp)].append(i)
        keep = {0, len(profile) - 1}
        for group in bins.values():
            for trace in (red, signal):
                keep.add(min(group, key=trace.__getitem__))
                keep.add(max(group, key=trace.__getitem__))
        indices = sorted(keep)
    # Extend each terminal window's value only as far as its measured boundary.
    xs_mb = [int(profile[0]["start0"]) / 1e6, *(xs[i] / 1e6 for i in indices), int(profile[-1]["end0"]) / 1e6]

    def normalized(trace):
        scale = max(map(abs, trace)) or 1.0
        return [trace[i] / scale for i in (0, *indices, len(profile) - 1)]

    return {"xs_mb": xs_mb, "redundancy_norm": normalized(red), "signal_norm": normalized(signal)}


def _refine_payload(refine_dir, rows):
    profiles = read_scan_profiles(refine_dir, ((r["sample"], r["chrom"]) for r in rows))
    n_samples = len({row["sample"] for row in rows})
    scans, table = [], []
    for row in rows:
        sample, chrom = row["sample"], row["chrom"]
        start, end = int(row["refined_start0"]), int(row["refined_end0"])
        chrom_bp = int(row["end0"])
        profile = profiles.get((sample, chrom))
        scans.append({
            "key": f"{sample}/{chrom}", "chrom": f"{sample}/{chrom}" if n_samples > 1 else chrom,
            "locus": f"{sample} {chrom}", "chrom_mb": chrom_bp / 1e6,
            "core_start_mb": start / 1e6, "core_end_mb": end / 1e6,
            "mode": row.get("selected_mode", "auto"), "snr": round(_safe_float(row.get("snr")), 2),
            **(_sample_scan(profile, chrom_bp) if profile else {}),
        })
        table.append({
            "sample": sample, "chrom": chrom, "label": f"{sample} / {chrom}",
            "chrom_length_mb": (chrom_bp - int(row.get("start0", 0))) / 1e6,
            "start0": start, "end0": end,
            "span_mb": f"{start / 1e6} – {end / 1e6} Mb", "core_size_mb": (end - start) / 1e6,
            "branch": row.get("selected_mode", "auto"), "qc_status": row.get("qc_status") or "ok",
            "branch_conflict": str(row.get("branch_conflict", "")).lower() in ("1", "true"),
            "sat_pct": None, "rep_pct": None, "median_div_jc": "NA",
        })
    return {"n_samples": n_samples, "n_cores": len(table), "table_rows": table, "dual_scan_list": scans,
            "n_low_confidence": sum(r["qc_status"] == "low_confidence" for r in table)}


def _atom_payload(atom_dir, summary, previous, truth_intervals=None):
    refined = {(r["sample"], r["chrom"]): r for r in previous["table_rows"]}
    table, per_core, all_atoms = [], {}, []
    for row in summary:
        key = row["sample"], row["chrom"]
        ref = refined[key]
        zero = row.get("qc_status") == "zero_coverage" or _safe_int(row.get("assigned_bp"), -1) == 0
        qc = ref["qc_status"]
        if qc == "ok" and zero:
            qc = "zero_coverage"
        median = None if zero else _safe_float(row.get("median_div_jc"), None)
        table.append({
            **ref, "qc_status": qc, "atom_qc": "zero_coverage" if zero else "ok",
            "sat_pct": round(_safe_float(row.get("sat_fraction")) * 100, 1),
            "rep_pct": round(_safe_float(row.get("rep_fraction")) * 100, 1),
            "median_div_jc": round(median, 4) if median is not None else "NA",
        })
        path = atom_dir / "atoms" / f"{key[0]}_{key[1]}.atoms.tsv.gz"
        atoms = [{
            "start0": int(a["start0"]), "end0": int(a["end0"]), "bp": int(a["bp"]),
            "div_jc": float(a["div_jc"]), "channel": a["channel"], "cluster": a.get("cluster", ""),
            "family": a.get("known_family", ""),
        } for a in read_tsv(path)] if path.is_file() else []
        per_core[key] = atoms
        all_atoms.extend(atoms)

    ranks = _rank_clusters(all_atoms)
    tracks, details, per_core_bins = [], [], {}
    histograms, bars, gradients = [], [], []
    max_bp = max(r["end0"] - r["start0"] for r in table)
    for row in table:
        key = row["sample"], row["chrom"]
        chrom = "/".join(key) if previous["n_samples"] > 1 else row["chrom"]
        label = " ".join(key)
        c0, c1 = row["start0"], row["end0"]
        span = c1 - c0
        atoms = per_core[key]
        tuples = [(a["start0"], a["end0"], a["bp"], a["div_jc"], a["cluster"], a["channel"]) for a in atoms]
        per_core_bins[key] = _binned_atoms(tuples, np.linspace(c0, c1, 21))[:2]
        gradients.append(_build_onion_entry([row], per_core_bins, chrom, label))
        mass, weighted, _ = _binned_atoms(tuples, np.linspace(c0, c1, 97))
        strip = _fraction(weighted.sum(axis=0), mass.sum(axis=(0, 1)))

        clusters = Counter()
        for a in atoms:
            clusters[a["cluster"] or a["channel"]] += a["bp"]
        sub_tracks = []
        for name, bp in clusters.most_common(4):
            sub_atoms = [a for a in atoms if (a["cluster"] or a["channel"]) == name]
            families = Counter()
            for atom in sub_atoms:
                if atom["family"]:
                    families[atom["family"]] += atom["bp"]
            label_name = f"{name} ({families.most_common(1)[0][0]})" if families else name
            sub_tracks.append({
                "name": label_name, "slot": ranks[name], "pct": round(bp / span * 100, 1), "mb": round(bp / 1e6, 3),
                "segments": _compress_barcode_segments(sub_atoms, c0, c1, span, c0, n_bins=260, rank_map=ranks),
            })
        tracks.append({
            "chrom": chrom, "label": chrom, "span_frac": span / max_bp, "core_mb": span / 1e6,
            "rep_kb": round(sum(a["bp"] for a in atoms if a["channel"] == "REP") / 1000),
            "index": len(details),
        })
        details.append({
            "chrom": chrom, "label": label, "start_mb": c0 / 1e6, "end_mb": c1 / 1e6, "core_mb": span / 1e6,
            "reference": [[(max(a, c0) - c0) / span, (min(b, c1) - c0) / span]
                          for a, b in _reference_spans(truth_intervals or {}, key) if a < c1 and b > c0],
            "segments": _compress_barcode_segments(atoms, c0, c1, span, c0, rank_map=ranks),
            "djc_strip": [round(float(v), 4) if np.isfinite(v) else None for v in strip],
            "sub_tracks": sub_tracks,
        })
        hist = _build_div_hist_entry(atoms, chrom, label, ranks)
        histograms.append(hist)
        bars.append({
            "chrom": chrom, "young_pct": hist["young_pct"], "median_djc": hist["median_djc"],
            "dom_cluster": clusters.most_common(1)[0][0] if clusters else "—",
        })

    if len(table) > 1:
        histograms.insert(0, _build_div_hist_entry(all_atoms, "ALL", "All cores", ranks))
        gradients.insert(0, _build_onion_entry(table, per_core_bins, "ALL", "All cores"))
        # CLI Fig. 5 groups multi-sample panels by homologous chromosome.
        if previous["n_samples"] > 1:
            by_chrom = defaultdict(list)
            for row in table:
                by_chrom[row["chrom"]].append(row)
            if len(by_chrom) > 1:
                for chrom, rows in by_chrom.items():
                    if len(rows) > 1:
                        gradients.append(_build_onion_entry(rows, per_core_bins, chrom, chrom))
    write_summary_xlsx(table, atom_dir.parent / "CentAtom_Summary.xlsx")
    return {
        "table_rows": table, "n_cores": len(table), "mass_unit": histograms[0]["unit"],
        "max_core_mb": max_bp / 1e6, "barcodes": tracks, "barcode_detail_list": details,
        "div_hist_list": histograms, "div_summary": bars, "onion_2d_list": gradients,
    }


def _pair_summary(pairs):
    """Fit and correlate the whole group. Only the displayed dots are subsampled."""
    n = len(pairs)
    r = fit = None
    if n >= 2:
        xs, ys = np.asarray(pairs).T
        if np.ptp(xs) and np.ptp(ys):
            r = float(np.corrcoef(xs, ys)[0, 1])
            dx = xs - xs.mean()
            slope = float(dx @ (ys - ys.mean()) / (dx @ dx))
            fit = [slope, float(ys.mean() - slope * xs.mean())]
    indices = np.linspace(0, n - 1, 240, dtype=int) if n > 240 else range(n)
    return {
        "n_pairs": n, "corr_r": r, "fit": fit,
        "pair_dots": [{"x": pairs[i][0], "y": pairs[i][1]} for i in indices],
    }


def _turnover_payload(comp_dir, table, unit):
    scale = 1000 if unit == "kb" else 1
    by_chrom = {r["chrom"]: [] for r in table}
    excluded = {(r["sample"], r["chrom"]) for r in table if r.get("atom_qc") == "zero_coverage"}
    turnover = comp_dir / "turnover_by_sample.tsv"
    if turnover.is_file():
        for row in read_tsv(turnover):
            lost = float(row.get("Destruction_Mb", row.get("Unmatched_Source_Mb", 0))) * scale
            gained = float(row.get("Creation_Mb", row.get("Unmatched_Target_Mb", 0))) * scale
            by_chrom.setdefault(row["chrom"], []).append({
                "chrom": row["chrom"], "label": row["sample"], "lost": lost, "gained": gained, "net": gained - lost,
            })

    pairs = defaultdict(list)
    gene_path = comp_dir / "mantel_pairs.tsv"
    repeat_path = comp_dir / "pairwise_distances.tsv"
    gene = read_tsv(gene_path) if gene_path.is_file() else []
    x_label, y_label = f"Repeat L1 ({unit})", f"Partial-flow OT ({unit})"
    if gene:
        # One independent reference and one distance metric per comparison.
        method_order = ["within_cluster_tv_partial_abs", "div_hist_abs_l1", "div_hist_unit_l1"]
        method, gold = min(
            ((r.get("method") or method_order[0], r.get("gold") or "distance") for r in gene),
            key=lambda k: (method_order.index(k[0]), k[1] != "D_gene_chr", k[1]),
        )
        x_label = f"Gene distance ({gold})"
        if method == "div_hist_abs_l1":
            y_label = f"Repeat L1 ({unit})"
        elif method == "div_hist_unit_l1":
            y_label = "Repeat L1 (unit mass)"
        for row in gene:
            if (row.get("method") or method_order[0], row.get("gold") or "distance") != (method, gold):
                continue
            x = _safe_float(row.get("gene_distance"), None)
            y = _safe_float(row.get("centatom_distance"), None)
            if x is not None and y is not None:
                pairs[row["chrom"]].append((x, y if method == "div_hist_unit_l1" else y * scale))
    elif repeat_path.is_file():
        for row in read_tsv(repeat_path):
            chrom = row["chrom_a"]
            if chrom != row["chrom_b"] or any((row.get(s), chrom) in excluded for s in ("sample_a", "sample_b")):
                continue
            x = _safe_float(row.get("div_hist_abs_l1"), None)
            y = _safe_float(row.get("within_cluster_tv_partial_abs"), None)
            if x is not None and y is not None:
                pairs[chrom].append((x * scale, y * scale))

    def group(chrom, rows, points):
        return {"chrom": chrom, "unit": unit, "rows": rows, "x_label": x_label, "y_label": y_label,
                "gene_distance": bool(gene), **_pair_summary(points)}

    groups = [group(ch, rows, pairs[ch]) for ch, rows in by_chrom.items()]
    if len(groups) > 1 or "all" in pairs:
        rows = [dict(r, label=f"{r['label']}/{ch}") for ch, entries in by_chrom.items() for r in entries]
        groups.insert(0, group("ALL", rows, [p for points in pairs.values() for p in points]))
    return {"turnover_groups": groups}


def _homolog_diagnostics(rows):
    samples, normalized = defaultdict(set), defaultdict(set)
    for row in rows:
        samples[row["chrom"]].add(row["sample"])
        normalized[normalize_chrom_name(row["chrom"])].add(row["sample"])
    count = sum(len(ids) >= 2 for ids in samples.values())
    return {"n_homologous_chroms": count,
            "can_normalize_homologs": count == 0 and any(len(ids) >= 2 for ids in normalized.values())}


def build_studio_payload(outdir: Path, *, stage=None, previous=None, truth_intervals=None) -> dict:
    """Publish a new snapshot without mutating data being served by the HTTP thread."""
    outdir = Path(outdir)
    refine_dir, atom_dir = outdir / "refine", outdir / "atomize"
    payload = dict(previous or {})
    if previous is None:
        manifest = outdir / "run_manifest.json"
        if manifest.is_file():
            payload["input_filter"] = json.loads(manifest.read_text(encoding="utf-8")).get("input_filter", {})
        ref = refine_dir / "refine_summary.tsv"
        payload.update(_refine_payload(refine_dir, read_tsv(ref) if ref.is_file() else []))
        payload.update(_homolog_diagnostics(payload["table_rows"]))
    # Library discovery unlocks no additional visual data.
    if stage in (1, 2):
        return payload
    if previous is None or stage == 3:
        path = atom_dir / "atomize_summary.tsv"
        summary = read_tsv(path) if path.is_file() else []
        if summary:
            if not payload["table_rows"]:
                rows = [dict(r, refined_start0=r["start0"], refined_end0=r["end0"]) for r in summary]
                payload.update(_refine_payload(refine_dir, rows))
            payload.update(_atom_payload(atom_dir, summary, payload, truth_intervals))
            payload.update(_homolog_diagnostics(payload["table_rows"]))
    if stage == 3:
        return payload
    table = payload["table_rows"]
    multi = payload["n_samples"] > 1
    payload["cli_figures"] = _collect_cli_figures(outdir / "plot", table, multi)
    if multi:
        payload.update(_turnover_payload(outdir / "compare", table, payload.get("mass_unit", "Mb")))
    return payload
