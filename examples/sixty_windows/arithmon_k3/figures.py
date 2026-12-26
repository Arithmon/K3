"""Accessible, strictly XML-validated SVG figures with distinct markers and textual legends (stdlib only)."""
from __future__ import annotations

from fractions import Fraction as F
from html import escape
import xml.etree.ElementTree as ET


def _xe(text: str) -> str:
    """Escape XML text/attributes exactly once."""
    return escape(str(text), quote=True)


def validate_svg_xml(svg_markup: str, name: str = "svg") -> None:
    """Validate that svg_markup is well-formed XML with root <svg> and no <script> elements."""
    if not isinstance(svg_markup, str) or not svg_markup.strip():
        raise ValueError(f"Empty or non-string SVG markup in {name}")
    try:
        root = ET.fromstring(svg_markup)
    except ET.ParseError as exc:
        raise ValueError(f"Malformed SVG XML in {name}: {exc}") from exc
    tag_local = root.tag.split("}")[-1] if "}" in root.tag else root.tag
    if tag_local != "svg":
        raise ValueError(f"Unexpected SVG root tag {root.tag!r} in {name}")
    for elem in root.iter():
        local = elem.tag.split("}")[-1] if "}" in elem.tag else elem.tag
        if local.lower() == "script":
            raise ValueError(f"Disallowed <script> element in {name}")


def svg_sixty_windows(charts: list[dict], selected: tuple[list[int], int] | None = None) -> str:
    """Render an accessible XML-validated SVG bar chart of the 60 sorted triangle sufficient relative radii."""
    shapes = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 370" width="100%" '
        'role="img" aria-label="Sixty sufficient relative radii sorted from smallest (261/65536) to largest (35553/65536)">',
        "<title>One surface, sixty windows: triangle sufficient relative radii sorted by size</title>",
        "<desc>Bar chart of 60 coordinate charts sorted from 261/65536 to 35553/65536 (45 distinct radii). "
        "Extremes are marked with triangles; optional selected chart is marked with a diamond.</desc>",
        '<rect width="880" height="370" rx="12" fill="#0d2230"/>',
        '<g font-family="sans-serif" fill="#f2f7f7">',
        '<text x="24" y="32" font-size="19" font-weight="bold">One point, sixty choices of coordinates (triangle bound)</text>',
        '<text x="24" y="54" font-size="13" fill="#c7dde2">'
        "Sufficient relative coordinate radius r = m/65536 at w_j = 1/P'(mu_j)  |  45 distinct radii  |  NOT geodesic distance</text>",
    ]
    for k in range(4):
        y = 276 - 60 * k
        shapes.append(f'<path d="M58 {y}H844" stroke="#365768" stroke-dasharray="3,3"/>')
        shapes.append(f'<text x="18" y="{y + 4}" font-size="12" fill="#d5e6ea">{k / 5:.1f}</text>')

    for idx, row in enumerate(charts):
        rad_f = float(F(row["radius"]))
        height = max(2.0, 300.0 * rad_f)
        is_selected = selected is not None and row["S"] == selected[0] and row["g"] == selected[1]
        is_extreme = idx in (0, len(charts) - 1)
        if is_selected:
            color = "#ff6b6b"
            stroke = "#ffffff"
        elif is_extreme:
            color = "#ffbe55"
            stroke = "#fff2cc"
        else:
            color = "#56cbb9"
            stroke = "none"
        title = _xe(f"S={row['S']}, g={row['g']}, r={row['radius']} ({rad_f:.5f}), C={row['C']}")
        x = 60 + idx * 13.0
        y_top = 276 - height
        shapes.append(
            f'<rect x="{x:.1f}" y="{y_top:.2f}" width="9.8" height="{height:.2f}" '
            f'fill="{color}" stroke="{stroke}" stroke-width="1"><title>{title}</title></rect>'
        )
        cx = x + 4.9
        if is_selected:
            shapes.append(
                f'<polygon points="{cx:.1f},{y_top - 11:.2f} {cx + 5:.1f},{y_top - 6:.2f} '
                f'{cx:.1f},{y_top - 1:.2f} {cx - 5:.1f},{y_top - 6:.2f}" fill="#ff6b6b" stroke="#ffffff" stroke-width="1"/>'
            )
        elif is_extreme:
            shapes.append(
                f'<polygon points="{cx:.1f},{y_top - 10:.2f} {cx + 4.5:.1f},{y_top - 2:.2f} '
                f'{cx - 4.5:.1f},{y_top - 2:.2f}" fill="#ffbe55" stroke="#ffffff" stroke-width="0.8"/>'
            )

    low, high = charts[0], charts[-1]
    low_txt = _xe(f"Smallest (▲): S={low['S']} g={low['g']} r={low['radius']} (~{float(F(low['radius'])):.5f})")
    high_txt = _xe(f"Largest (▲): S={high['S']} g={high['g']} r={high['radius']} (~{float(F(high['radius'])):.5f})")
    shapes.append(f'<text x="58" text-anchor="start" y="304" font-size="13" fill="#ffd28a">{low_txt}</text>')
    shapes.append(f'<text x="842" text-anchor="end" y="304" font-size="13" fill="#ffd28a">{high_txt}</text>')
    legend_text = "Legend: Teal bar = standard chart  |  Amber ▲ = extremes (min/max)"
    if selected is not None:
        legend_text += f"  |  Coral ◆ = selected S={selected[0]}, g={selected[1]}"
    shapes.append(f'<text x="24" y="344" font-size="12" fill="#d5e6ea">{_xe(legend_text)}</text>')
    shapes.append("</g></svg>")
    svg = "".join(shapes)
    validate_svg_xml(svg, "sixty_windows.svg")
    return svg


def svg_radius_comparison(
    charts: list[dict],
    threshold_real_part_rows: list[dict],
    selected: tuple[list[int], int] | None = None,
    threshold_polydisk_rows: list[dict] | None = None,
) -> str:
    """Compare triangle bound, Real part (r<=1/2), and polydisk (all 60 charts) linked strictly by (S, g)."""
    real_part_by_key = {(tuple(r["S"]), r["g"]): r for r in threshold_real_part_rows}
    polydisk_by_key = {(tuple(r["S"]), r["g"]): r for r in threshold_polydisk_rows} if threshold_polydisk_rows is not None else None
    has_polydisk = polydisk_by_key is not None

    max_val = 1.1 if has_polydisk else 0.6
    y_base = 318.0
    scale = 210.0 if has_polydisk else 360.0

    subtitle = (
        "Triangle bound (teal) vs. Real-part r=1/2 bound vs. Polydisk exact 60-chart grid bracket (59/60 improved; relative coordinates only, NOT geodesic)"
        if has_polydisk
        else "Historical triangle bound (solid) vs. Real-part exact branch threshold up to r = 1/2 (54 exact_grid, 6 lower_bound)"
    )
    desc_text = (
        "Overlaid comparison across all 60 charts linked by (S, g). Solid teal bars show the historical triangle bound; "
        "gold bars with circles show Polydisk exact grid last_safe_m up to r=1; violet hatched extensions past r=1 mark "
        "chart (1,2,4), g=3 (last_safe_m=68216, no zero through r=1). Relative coordinate radii only, not geodesic distances."
        if has_polydisk
        else "Overlaid comparison across all 60 charts linked by (S, g) showing historical triangle bound vs Real-part r<=1/2 thresholds."
    )

    shapes = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 425" width="100%" '
        f'role="img" aria-label="{_xe(subtitle)}">',
        "<title>Relative coordinate radius guarantees across all 60 charts (not geodesic distance)</title>",
        f"<desc>{_xe(desc_text)}</desc>",
        "<defs>"
        '<pattern id="diagHatch" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
        '<line x1="0" y1="0" x2="0" y2="6" stroke="#e4c6ff" stroke-width="2"/>'
        "</pattern></defs>",
        '<rect width="920" height="425" rx="12" fill="#0d2230"/>',
        '<g font-family="sans-serif" fill="#f2f7f7">',
        '<text x="24" y="30" font-size="18" font-weight="bold">Relative-coordinate radius guarantees on all 60 charts (Polydisk)</text>',
        f'<text x="24" y="51" font-size="12" fill="#c7dde2">{_xe(subtitle)}</text>',
    ]

    grid_levels = (
        (
            (0.0, "0.0", "none", "#4e7385"),
            (0.25, "0.25", "3,3", "#365768"),
            (0.5, "0.5", "6,3", "#ffbe55"),
            (0.75, "0.75", "3,3", "#365768"),
            (1.0, "1.0", "6,3", "#d4a6ff"),
        )
        if has_polydisk
        else (
            (0.0, "0.0", "none", "#4e7385"),
            (0.2, "0.2", "3,3", "#365768"),
            (0.4, "0.4", "3,3", "#365768"),
            (0.5, "0.5", "6,3", "#ffbe55"),
            (0.6, "0.6", "3,3", "#365768"),
        )
    )
    for val, label, dash, col in grid_levels:
        y = y_base - scale * val
        shapes.append(f'<path d="M58 {y:.1f}H884" stroke="{col}" stroke-dasharray="{dash}"/>')
        shapes.append(f'<text x="16" y="{y + 4:.1f}" font-size="11" fill="{col if val in (0.5, 1.0) else "#d5e6ea"}">{_xe(label)}</text>')

    shapes.append(
        f'<text x="882" y="{y_base - scale * 0.5 - 4:.1f}" text-anchor="end" font-size="11" fill="#ffd28a">'
        "r = 1/2 (real-part criterion limit)</text>"
    )
    if has_polydisk:
        shapes.append(
            f'<text x="882" y="{y_base - scale * 1.0 - 4:.1f}" text-anchor="end" font-size="11" fill="#e4c6ff">'
            "r = 1.0 (historical grid cap 65536)</text>"
        )

    for idx, row in enumerate(charts):
        key = (tuple(row["S"]), row["g"])
        v1row = real_part_by_key[key]
        r_tri = float(F(v1row["triangle_m"], v1row["denominator"]))
        if has_polydisk:
            v2row = polydisk_by_key[key]
            r_cert = float(F(v2row["last_safe_m"], v2row["denominator"]))
            is_beyond = bool(v2row["beyond_unit_disk"])
            tip_str = (
                f"S={row['S']}, g={row['g']}: triangle={v1row['triangle_m']}/65536, "
                f"Real-part={v1row['certified_m']} ({v1row['status']}), "
                f"Polydisk=[{v2row['last_safe_m']}, {v2row['first_zero_disk_m']}] (roots={v2row['roots_at_first_key']})"
            )
        else:
            r_cert = float(F(v1row["certified_m"], v1row["denominator"]))
            is_beyond = v1row["status"] == "lower_bound"
            tip_str = (
                f"S={row['S']}, g={row['g']}: triangle={v1row['triangle_m']}/65536, "
                f"Real-part={v1row['certified_m']}/65536 ({v1row['status']})"
            )

        is_selected = selected is not None and row["S"] == selected[0] and row["g"] == selected[1]
        x = 62 + idx * 13.6
        cx = x + 4.8
        h_tri = max(2.0, scale * min(r_tri, max_val))
        h_cert = max(2.0, scale * min(r_cert, max_val))
        y_tri = y_base - h_tri
        y_cert = y_base - h_cert
        tip = _xe(tip_str)

        if r_cert > r_tri:
            ext_fill = "url(#diagHatch)" if is_beyond else "#ffd166"
            ext_stroke = "#d4a6ff" if is_beyond else "#ffe6a3"
            shapes.append(
                f'<rect x="{x:.1f}" y="{y_cert:.2f}" width="9.6" height="{h_cert - h_tri:.2f}" '
                f'fill="{ext_fill}" stroke="{ext_stroke}" stroke-width="0.9"><title>{tip}</title></rect>'
            )
        base_fill = "#ff6b6b" if is_selected else "#47b8a8"
        base_stroke = "#ffffff" if is_selected else "none"
        shapes.append(
            f'<rect x="{x:.1f}" y="{y_tri:.2f}" width="9.6" height="{h_tri:.2f}" '
            f'fill="{base_fill}" stroke="{base_stroke}" stroke-width="1"><title>{tip}</title></rect>'
        )

        if is_selected:
            shapes.append(
                f'<polygon points="{cx:.1f},{y_cert - 9:.2f} {cx + 5:.1f},{y_cert - 4:.2f} '
                f'{cx:.1f},{y_cert + 1:.2f} {cx - 5:.1f},{y_cert - 4:.2f}" fill="#ff6b6b" stroke="#ffffff" stroke-width="1"/>'
            )
        elif is_beyond:
            shapes.append(
                f'<polygon points="{cx:.1f},{y_cert - 8:.2f} {cx + 3.8:.1f},{y_cert - 1.5:.2f} '
                f'{cx - 3.8:.1f},{y_cert - 1.5:.2f}" fill="#d4a6ff" stroke="#ffffff" stroke-width="0.8"/>'
            )
        else:
            shapes.append(
                f'<circle cx="{cx:.1f}" cy="{y_cert - 3.5:.2f}" r="2.2" fill="#ffd166" stroke="#0d2230" stroke-width="0.6"/>'
            )

    legend = (
        "Legend: Teal = triangle bound  |  Gold + ● = Polydisk bracket within r <= 1 (59 charts)  |  "
        "Hatched violet + ▲ = Polydisk extended beyond r = 1: (1,2,4), g=3 [68216, 68217]"
        if has_polydisk
        else "Legend: Teal = triangle bound  |  Gold + ● = Real-part exact_grid (54)  |  Hatched violet + ▲ = Real-part lower_bound (6)"
    )
    shapes.append(f'<text x="24" y="356" font-size="12" fill="#d5e6ea">{_xe(legend)}</text>')
    sel_note = f"Selected chart (Coral ◆): S={selected[0]}, g={selected[1]}   |   " if selected is not None else ""
    caveat = f"{sel_note}Relative coordinate radii at w_j = 1/P'(mu_j) ONLY — NOT geodesic distances and NO change to global Atlas coverage."
    shapes.append(f'<text x="24" y="378" font-size="12" fill="#c7dde2">{_xe(caveat)}</text>')
    shapes.append("</g></svg>")
    svg = "".join(shapes)
    validate_svg_xml(svg, "sixty_windows_comparison.svg")
    return svg


def svg_two_disks_face_criterion(polydisk_row: dict) -> str:
    """Pedagogical SVG illustrating the two relative coordinate disks |x-1|<=r and |y-1|<=r and face criterion."""
    S_list = polydisk_row["S"]
    g = polydisk_row["g"]
    free = polydisk_row["free"]
    tri_m = polydisk_row["triangle_m"]
    real_part_m = polydisk_row["real_part_certified_m"]
    real_part_st = polydisk_row["real_part_status"]
    safe_m = polydisk_row["last_safe_m"]
    first_m = polydisk_row["first_zero_disk_m"]
    cap_txt = (
        f"Capped grid (m <= 65536): {polydisk_row['capped_status']} (extended bracket [{safe_m}, {first_m}]/65536)"
        if polydisk_row["beyond_unit_disk"]
        else f"Polydisk exact grid bracket: safe {safe_m}/65536, first disk containing a zero {first_m}/65536"
    )
    r_tri_f = float(F(tri_m, 65536))
    r_safe_f = float(F(safe_m, 65536))

    # Map radius onto pixel radius in [14, 76] for clear visual comparison
    max_r = max(r_safe_f, 0.55)
    px_safe = max(18.0, min(74.0, 70.0 * (r_safe_f / max_r)))
    px_tri = max(10.0, min(px_safe - 3.0 if r_safe_f > r_tri_f else px_safe, 70.0 * (r_tri_f / max_r)))

    title_str = f"Two relative-coordinate disks for chart S={S_list}, g={g} (free coords z_{free[0]}, z_{free[1]})"
    desc_str = (
        f"Schematic of the complex polydisk |x-1|<=r and |y-1|<=r for chart S={S_list}, g={g}. "
        f"Any interior zero continues to at least one boundary circle (face). "
        f"Triangle bound={tri_m}/65536, Real-part={real_part_m}/65536 ({real_part_st}), Polydisk=[{safe_m}, {first_m}]/65536. "
        f"Relative coordinate radius only, not geodesic distance."
    )
    roots_key = polydisk_row["roots_at_first_key"]
    footer_line = (
        f"Triangle (dashed teal): {tri_m}/65536 (~{r_tri_f:.5f})   |   "
        f"Real part: {real_part_m}/65536 ({real_part_st})   |   "
        f"Witness root(s) at first failing disk: {roots_key}"
    )
    shapes = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 330" width="100%" '
        f'role="img" aria-label="{_xe(title_str)}">',
        f"<title>{_xe(title_str)}</title>",
        f"<desc>{_xe(desc_str)}</desc>",
        '<rect width="880" height="330" rx="12" fill="#0d2230"/>',
        '<g font-family="sans-serif" fill="#f2f7f7">',
        f'<text x="24" y="32" font-size="18" font-weight="bold">{_xe(title_str)}</text>',
        '<text x="24" y="53" font-size="12" fill="#c7dde2">'
        "Face reduction: a zero of R_i = 1 + b(x^2-1) + c(y^2-1) inside implies a zero on |x-1| = r or |y-1| = r (both tested)</text>",
        # Left disk: x = 1 + d_1
        '<rect x="24" y="72" width="390" height="190" rx="8" fill="#123042" stroke="#365768"/>',
        f'<text x="219" y="94" text-anchor="middle" font-size="13" font-weight="bold" fill="#ffd28a">'
        f'{_xe(f"Free coordinate 1 (index {free[0]}): x = 1 + d_1")}</text>',
        '<line x1="80" y1="176" x2="360" y2="176" stroke="#3c6275" stroke-dasharray="3,3"/>',
        '<line x1="219" y1="104" x2="219" y2="248" stroke="#3c6275" stroke-dasharray="3,3"/>',
        f'<circle cx="219" cy="176" r="{px_safe:.1f}" fill="#ffd166" fill-opacity="0.20" stroke="#ffd166" stroke-width="2.2"/>',
        f'<circle cx="219" cy="176" r="{px_tri:.1f}" fill="#47b8a8" fill-opacity="0.32" stroke="#56cbb9" stroke-width="1.6" stroke-dasharray="4,2"/>',
        '<circle cx="219" cy="176" r="3.5" fill="#ffffff"/>',
        '<text x="226" y="172" font-size="11" fill="#ffffff">x = 1</text>',
        f'<text x="219" y="254" text-anchor="middle" font-size="11" fill="#d5e6ea">'
        "Face 1 circle: |x - 1| = r (parameterized by t = cos theta in [-1, 1])</text>",
        # Right disk: y = 1 + d_2
        '<rect x="466" y="72" width="390" height="190" rx="8" fill="#123042" stroke="#365768"/>',
        f'<text x="661" y="94" text-anchor="middle" font-size="13" font-weight="bold" fill="#ffd28a">'
        f'{_xe(f"Free coordinate 2 (index {free[1]}): y = 1 + d_2")}</text>',
        '<line x1="522" y1="176" x2="802" y2="176" stroke="#3c6275" stroke-dasharray="3,3"/>',
        '<line x1="661" y1="104" x2="661" y2="248" stroke="#3c6275" stroke-dasharray="3,3"/>',
        f'<circle cx="661" cy="176" r="{px_safe:.1f}" fill="#ffd166" fill-opacity="0.20" stroke="#ffd166" stroke-width="2.2"/>',
        f'<circle cx="661" cy="176" r="{px_tri:.1f}" fill="#47b8a8" fill-opacity="0.32" stroke="#56cbb9" stroke-width="1.6" stroke-dasharray="4,2"/>',
        '<circle cx="661" cy="176" r="3.5" fill="#ffffff"/>',
        '<text x="668" y="172" font-size="11" fill="#ffffff">y = 1</text>',
        '<text x="661" y="254" text-anchor="middle" font-size="11" fill="#d5e6ea">'
        "Face 2 circle: |y - 1| = r (tested symmetrically by swapping b and c)</text>",
        # Footer comparison
        f'<text x="24" y="286" font-size="12" fill="#f2f7f7">{_xe(footer_line)}</text>',
        f'<text x="24" y="308" font-size="12" fill="#ffd28a">{_xe(cap_txt)}  |  Relative coordinates only (NOT geodesic radius)</text>',
        "</g></svg>",
    ]
    svg = "".join(shapes)
    validate_svg_xml(svg, "two_disks_face_criterion.svg")
    return svg


def svg_sixty_four_grid(decisions: list[dict]) -> str:
    """Render an accessible XML-validated SVG grid of the 64 Gamma-orbit decisions."""
    unconj = [d for d in decisions if not d["conjugated"]]
    conj = [d for d in decisions if d["conjugated"]]
    desc_text = (
        "2 by 32 grid of Gamma-group actions on a generic point. Star marks the unique strict representative in D^o; "
        "circle marks the unique image with Re>0 and Im(Z_1/Z_0)<0; dot marks the 62 images outside."
    )
    legend_text = "Amber ★ = unique strict representative in D^o  |  Teal ○ = Re(Z_j/Z_0)>0, Im(Z_1/Z_0)<0  |  Slate · = outside D^o"
    shapes = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 235" width="100%" '
        'role="img" aria-label="Sixty-four Gamma symmetry decisions: 32 projective sign changes by 2 conjugation states">',
        "<title>Sixty-four Gamma images: exactly one strict representative inside D^o</title>",
        f"<desc>{_xe(desc_text)}</desc>",
        '<rect width="880" height="235" rx="12" fill="#0d2230"/>',
        '<g font-family="sans-serif" fill="#f2f7f7">',
        '<text x="24" y="30" font-size="18" font-weight="bold">Sixty-four elements of Gamma (32 projective signs x 2 conjugations)</text>',
        f'<text x="24" y="51" font-size="12" fill="#c7dde2">{_xe(legend_text)}</text>',
        '<text x="24" y="99" font-size="13" fill="#f2f7f7">Identity</text>',
        '<text x="24" y="151" font-size="13" fill="#f2f7f7">Conjugated</text>',
    ]
    for row_idx, row_items in enumerate((unconj, conj)):
        y = 76 + row_idx * 52
        for col_idx, item in enumerate(row_items):
            x = 114 + col_idx * 23.0
            if item["in_strict_domain"]:
                fill = "#ffbe55"
                stroke = "#ffffff"
                sym = "★"
                sym_fill = "#0d2230"
                label = "STRICT REPRESENTATIVE"
            elif item["re_all_positive"]:
                fill = "#38a397"
                stroke = "#b2f2e8"
                sym = "○"
                sym_fill = "#ffffff"
                label = "Re>0, Im(Z_1/Z_0)<0"
            else:
                fill = "#1e3e4f"
                stroke = "#466e82"
                sym = "·"
                sym_fill = "#95b5c4"
                label = "outside D^o"
            sign_str = "".join("+" if s > 0 else "-" for s in item["signs"])
            conj_str = "conj" if item["conjugated"] else "id"
            tip = _xe(f"({conj_str}, signs={sign_str}): {label}")
            shapes.append(
                f'<rect x="{x:.1f}" y="{y}" width="19" height="34" rx="3" '
                f'fill="{fill}" stroke="{stroke}" stroke-width="1.2"><title>{tip}</title></rect>'
            )
            shapes.append(
                f'<text x="{x + 9.5:.1f}" y="{y + 22}" text-anchor="middle" font-size="13" '
                f'font-weight="bold" fill="{sym_fill}" pointer-events="none">{sym}</text>'
            )
    shapes.append(
        '<text x="24" y="206" font-size="12" fill="#c7dde2">'
        "Columns: 32 projective sign choices on (Z_1..Z_5)/Z_0 from ----- (left) to +++++ (right). "
        "Single generic orbit illustration only; does not certify global coverage.</text>"
    )
    shapes.append("</g></svg>")
    svg = "".join(shapes)
    validate_svg_xml(svg, "sixty_four_images.svg")
    return svg


def display_svg_if_available(svg_markup: str, fallback_text: str) -> bool:
    """Display SVG in Jupyter/IPython when available; print fallback text in plain Python."""
    validate_svg_xml(svg_markup, "display_svg")
    try:
        from IPython.display import SVG, display  # type: ignore
    except ImportError:
        print(fallback_text)
        return False
    display(SVG(svg_markup))
    return True
