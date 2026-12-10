"""Figures: hub panels and the three network views (rings, E3-mediated, tree).

`NetworkFigures` holds the figure settings of the parameter file. Its drawing mode (scRNA rings on or off, the
node area per number of lines of evidence, and the node-size legend) is switched with `NetworkFigures.mode()`
for the figures of appendix A, Part 9 and Part 10, and restored afterwards.
"""
from contextlib import contextmanager

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

DIRECTION_TEXT = {"up": "higher in KO", "down": "lower in KO", "both": "changed in KO"}
KO_LABEL = dict(color="black", fontsize=8, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="black", lw=0.8))
R_E3, R_SUB = 0.55, 1.0          # radii of the E3 ring and the substrate ring

# (file key, method name, title, panel size for all KOs, panel size for one KO)
NETWORK_VIEWS = [("rings", "plot_layered_panels", "KO → E3 ring → substrate ring",
                  dict(panel_size=4.8), dict(panel_size=8, label_size=9)),
                 ("E3mediated", "plot_e3_mediated_panels", "KO → E3 → substrate, no direct KO–substrate spokes",
                  dict(panel_size=4.8), dict(panel_size=8, label_size=9)),
                 ("tree", "plot_tree_panels", "KO → E3 → substrate tree",
                  dict(depth_size=5.0), dict(depth_size=7, label_size=8.5))]


def describe(c):
    """Cut-off dict -> short text for titles."""
    parts = [f"P < {c['p_cutoff']}"]
    if c.get("min_log2fc"):
        parts.append(f"|log2FC| ≥ {c['min_log2fc']}")
    if c.get("fdr_cutoff"):
        parts.append(f"FDR < {c['fdr_cutoff']}")
    if c.get("min_valid_frac"):
        parts.append(f"quantified in ≥ {c['min_valid_frac']:.0%} of KO cells")
    return f"{DIRECTION_TEXT[c.get('direction', 'up')]} ({', '.join(parts)})"


def evidence_size_column(sizes, levels, n_total, names, floor_note=None):
    """Legend column for node size: one marker per evidence level in `levels`, then the list of lines.
    `floor_note` is added to the label of the lowest level."""
    return ([Line2D([], [], ls="", marker="o", ms=np.sqrt(sizes[k]), mfc="#BDBDBD", mec="black",
                    label=f"{k} of {n_total} lines of evidence" + (f" ({floor_note})" if floor_note and k == levels[0] else ""))
             for k in levels]
            + [Line2D([], [], lw=0, label=f"({', '.join(names)})")])


def evidence_names(data):
    """Lines of evidence of steps 6-7 present in `data`."""
    return (["single-KO MS"] + (["scRNA"] if "RNA_call" in data.columns else [])
            + (["double-KO MS"] if "DKO_call" in data.columns else []))


class NetworkFigures:
    """Draws and saves the hub panels and network views of a run."""

    def __init__(self, cfg, ko_order, writer):
        self.cfg, self.ko_order, self.writer = cfg, ko_order, writer
        self.node_style = {True: (cfg.KO_LINK_COLOR, "black", "STRING link to the KO gene"),   # STRING_link_to_KO
                           False: (cfg.NO_LINK_COLOR, "none", "No STRING link")}              # -> fill, edge, label
        self.rna_rings = True                   # green/red scRNA ring around each node (steps 6-7)
        self.evidence_sizes = cfg.EVIDENCE_SIZES
        self.size_legend = None                 # callable(data) -> legend column; None = steps 6-7 default

    @contextmanager
    def mode(self, rna_rings=True, evidence_sizes=None, size_legend=None):
        """Temporarily change the drawing mode (rings, node area per evidence level, node-size legend)."""
        kept = (self.rna_rings, self.evidence_sizes, self.size_legend)
        self.rna_rings = rna_rings
        self.evidence_sizes = self.cfg.EVIDENCE_SIZES if evidence_sizes is None else evidence_sizes
        self.size_legend = size_legend
        try:
            yield self
        finally:
            self.rna_rings, self.evidence_sizes, self.size_legend = kept

    # ---------------------------------------- shared helpers ----------------------------------------
    def _spoke_color(self, score):
        return self.cfg.UP_COLOR if score > 0 else self.cfg.DOWN_COLOR

    def _node_sizes(self, df, default):
        """Marker area per node: from n_evidence when present, otherwise `default`."""
        if "n_evidence" in df.columns:
            return df["n_evidence"].map(self.evidence_sizes).fillna(default).to_numpy(dtype=float)
        return np.full(len(df), float(default))

    def _rna_rings(self, ax, x, y, df, sizes, base_lw, node_zorder):
        """Green/red ring just outside each node, from df["RNA_call"] (step 6 onwards); nothing otherwise."""
        if not self.rna_rings or "RNA_call" not in df.columns or len(df) == 0:
            return
        c = self.cfg
        x, y, calls = np.asarray(x), np.asarray(y), df["RNA_call"].to_numpy()
        s_ring = (np.sqrt(sizes) + base_lw + c.RNA_BORDER_LW + 2 * c.RNA_RING_GAP) ** 2
        for call, color in [("RNA not changed", c.RNA_OK_COLOR), ("RNA same direction", c.RNA_UP_COLOR)]:
            m = calls == call
            if m.any():
                ax.scatter(x[m], y[m], s=s_ring[m], facecolors="white", edgecolors=color,
                           linewidths=c.RNA_BORDER_LW, zorder=node_zorder - 0.1)

    def _legend_layout(self, groups, data):
        """Legend entries in columns, one per group, plus a scRNA-ring column and a node-size column when `data`
        carries them; every column is padded to the same number of rows."""
        c = self.cfg
        groups = [list(g) for g in groups if g]
        if self.rna_rings and "RNA_call" in data.columns:
            fc = f", |log2FC| ≥ {c.RNA_MIN_LOG2FC}" if c.RNA_MIN_LOG2FC else ""
            ring = lambda color, text: Line2D([], [], ls="", marker="o", ms=9, mfc="white", mec=color,
                                              mew=c.RNA_BORDER_LW, label=text)
            groups.append([ring(c.RNA_OK_COLOR, "scRNA: no change like the protein → protein-level"),
                           ring(c.RNA_UP_COLOR, f"scRNA: changed like the protein (P < {c.RNA_P_CUTOFF}{fc})"),
                           Line2D([], [], lw=0, label="no ring: no usable scRNA data")])
        if self.size_legend is not None:
            groups.append(self.size_legend(data))
        elif "n_evidence" in data.columns:
            names = evidence_names(data)
            groups.append(evidence_size_column(self.evidence_sizes, range(1, len(names) + 1), len(names), names))
        rows = max(len(g) for g in groups)
        blank = Line2D([], [], lw=0, label=" ")
        return [h for g in groups for h in g + [blank] * (rows - len(g))], len(groups)

    @staticmethod
    def _panel_grid(n, cols, panel_size):
        rows = int(np.ceil(n / cols))
        fig, axes = plt.subplots(rows, cols, figsize=(cols * panel_size, rows * panel_size), constrained_layout=True)
        axes = np.atleast_1d(axes).ravel()
        for ax in axes[n:]:
            ax.remove()
        return fig, axes[:n]

    def _finish(self, fig, groups, title, save, data):
        """Legend on top, save into the step folder (save = (step, file name, description)), close."""
        handles, ncol = self._legend_layout(groups, data)
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=ncol,
                   frameon=False, fontsize=9, title=title, title_fontsize=11)
        if save:
            self.writer.figure(fig, *save)
        plt.close(fig)

    # ---------------------------------------- hub panels ----------------------------------------
    def _draw_hub(self, ax, ko, sub, label_size):
        """One star: the KO in the middle, hits clockwise from 12 o'clock, most significant first."""
        n = len(sub)
        ang = np.pi / 2 - 2 * np.pi * np.arange(n) / max(n, 1)
        x, y = np.cos(ang), np.sin(ang)
        for xi, yi, si in zip(x, y, sub["signed_log10P"].to_numpy()):
            ax.plot([0, xi], [0, yi], color=self._spoke_color(si), lw=float(np.clip(abs(si) * 0.8, 0.5, 6)),
                    alpha=0.5, zorder=1)
        sizes = self._node_sizes(sub, 90)
        linked = sub["STRING_link_to_KO"].to_numpy(dtype=bool)
        for flag, (face, edge, _) in self.node_style.items():
            m = linked == flag
            if m.any():
                ax.scatter(x[m], y[m], s=sizes[m], facecolors=face, edgecolors=edge, linewidths=1, zorder=3)
                self._rna_rings(ax, x[m], y[m], sub[m], sizes[m], base_lw=0 if edge == "none" else 1, node_zorder=3)
        if n > 16:                                   # many spokes: labels read outward along each spoke
            r_label = 1.09 + (0.05 if "n_evidence" in sub.columns or "RNA_call" in sub.columns else 0)
            for a, label in zip(ang, sub["gene"]):
                deg = np.degrees(a) % 360
                flip = 90 < deg < 270
                ax.text(r_label * np.cos(a), r_label * np.sin(a), label, rotation=deg - 180 if flip else deg,
                        rotation_mode="anchor", ha="right" if flip else "left", va="center",
                        fontsize=label_size - (1 if n > 30 else 0), zorder=4)
        else:
            for xi, yi, label in zip(x, y, sub["gene"]):
                ha = "left" if xi > 0.1 else "right" if xi < -0.1 else "center"
                va = "bottom" if yi > 0.8 else "top" if yi < -0.8 else "center"
                ax.text(1.15 * xi, 1.15 * yi, label, ha=ha, va=va, fontsize=label_size, zorder=4)
        ax.text(0, 0, ko, ha="center", va="center", zorder=5, **KO_LABEL)
        ax.set_xlim(-1.8, 1.8)
        ax.set_ylim(-1.8, 1.8)
        ax.set_aspect("equal")
        ax.axis("off")

    def plot_hub_panels(self, hits, kos=None, top_n=None, cols=4, panel_size=3.2, label_size=7.5, title=None, save=None):
        """One hub-and-spoke panel per KO (hits already sorted, most significant first)."""
        c = self.cfg
        if kos is None:
            kos = [k for k in self.ko_order if k in set(hits["KO"])]
        if not kos:
            print("Nothing to plot: no KO has hits at these cut-offs.")
            return
        fig, axes = self._panel_grid(len(kos), cols, panel_size)
        for ax, ko in zip(axes, kos):
            sub = hits[hits["KO"] == ko]
            shown = sub if top_n is None else sub.head(top_n)
            self._draw_hub(ax, ko, shown, label_size)
            n_text = f"top {len(shown)} of {len(sub)}" if len(shown) < len(sub) else f"n = {len(sub)}"
            ax.set_title(f"{ko} KO ({n_text})", fontsize=10, fontweight="bold")
        nodes = [Line2D([], [], ls="", marker="o", ms=8, mfc=face, mec=face if edge == "none" else edge, label=text)
                 for flag, (face, edge, text) in self.node_style.items() if (hits["STRING_link_to_KO"] == flag).any()]
        spokes = [Line2D([], [], color=color, lw=2.5, alpha=0.6, label=text)
                  for sign, color, text in [(1, c.UP_COLOR, "Higher in KO"), (-1, c.DOWN_COLOR, "Lower in KO")]
                  if (np.sign(hits["signed_log10P"]) == sign).any()]
        spokes.append(Line2D([], [], lw=0, label="Spoke width scales with −log10(P)"))
        self._finish(fig, [nodes, spokes], title, save, hits)

    # ---------------------------------------- network views: shared ----------------------------------------
    def _substrate_colors(self, subs):
        c = self.cfg
        if c.SUBSTRATE_COLOR_MODE == "single":
            return [c.SUBSTRATE_COLOR] * len(subs)
        if c.SUBSTRATE_COLOR_MODE == "link":
            return list(np.where(subs["STRING_score_KO"].notna(), c.KO_LINK_COLOR, c.E3_LINK_COLOR))
        raise ValueError('SUBSTRATE_COLOR_MODE must be "single" or "link"')

    def _draw_nodes(self, ax, ring, ring_xy, subs, subs_xy):
        """E3 and substrate nodes (size from n_evidence when present) with their scRNA rings."""
        c = self.cfg
        if len(subs):
            sizes = self._node_sizes(subs, c.LAYER_NODE_SIZE)
            x, y = zip(*subs_xy)
            ax.scatter(x, y, s=sizes, c=self._substrate_colors(subs), edgecolors="black", linewidths=0.8, zorder=4)
            self._rna_rings(ax, x, y, subs, sizes, base_lw=0.8, node_zorder=4)
        if len(ring):
            sizes = self._node_sizes(ring, c.LAYER_NODE_SIZE)
            x, y = zip(*ring_xy)
            linked = ring["STRING_score_KO"].notna().to_numpy()
            ax.scatter(x, y, s=sizes, c=list(np.where(linked, c.KO_LINK_COLOR, c.NO_LINK_COLOR)),
                       edgecolors=list(np.where(linked, "black", c.NO_LINK_COLOR)), linewidths=0.8, zorder=5)
            self._rna_rings(ax, x, y, ring, sizes, base_lw=0.8, node_zorder=5)

    def _network_handles(self, view):
        """Legend entries shared by the three network views."""
        c = self.cfg
        ms = np.sqrt(c.LAYER_NODE_SIZE)
        dot = lambda face, edge, text: Line2D([], [], ls="", marker="o", ms=ms, mfc=face, mec=edge, label=text)
        if c.SUBSTRATE_COLOR_MODE == "link":
            subs = [dot(c.KO_LINK_COLOR, "black", "Substrate: STRING link to the KO"),
                    dot(c.E3_LINK_COLOR, "black", "Substrate: STRING link to an E3 hit only")]
        else:
            text = {"rings": "Substrate: STRING link to the KO or an E3 hit"}.get(view, "Substrate: STRING link to an E3 hit")
            subs = [dot(c.SUBSTRATE_COLOR, "black", text)]
        measured = (f"Measured: {DIRECTION_TEXT[c.SUB_CUTOFFS['direction']]} (width ~ −log10 P)" if view == "rings"
                    else f"Measured KO → E3: {DIRECTION_TEXT[c.E3_CUTOFFS['direction']]} (width ~ −log10 P)")
        string_text = {"rings": "STRING: E3–substrate",
                       "E3": "STRING: substrate to its strongest-linked E3" if c.E3_VIEW_HOME_ONLY else "STRING: E3–substrate",
                       "tree": "STRING: substrate under its strongest-linked E3"}[view]
        lines = [Line2D([], [], color=c.UP_COLOR, lw=2.5, alpha=0.6, label=measured),
                 Line2D([], [], color=c.STRING_EDGE_COLOR, lw=1, ls=(0, (3, 2)), label=string_text)]
        if view == "tree" and c.TREE_SHOW_OTHER_E3_LINKS:
            lines.append(Line2D([], [], color=c.STRING_EDGE_COLOR, lw=0.8, ls=(0, (1, 2)), alpha=0.5,
                                label="STRING: link to another E3 hit"))
        e3 = [dot(c.KO_LINK_COLOR, "black", "E3: STRING link to the KO"),
              dot(c.NO_LINK_COLOR, c.NO_LINK_COLOR, "E3: no STRING link to the KO")]
        return [e3, subs, lines]

    # ---------------------------------------- rings view and E3-mediated view ----------------------------------------
    @staticmethod
    def _layer_angles(e3s, subs, homes, min_block=2):
        """Angle of every E3 and substrate on one shared ring of slots: each E3 heads a block with the substrates
        whose strongest E3 link it is (E3 in the middle); substrates linked only to the KO form a last block."""
        slots = []
        for e in e3s:
            kids = [("sub", s) for s, h in zip(subs, homes) if h == e]
            block = kids[:len(kids) // 2] + [("E3", e)] + kids[len(kids) // 2:]
            pad = max(min_block - len(block), 0)
            slots += [None] * (pad // 2) + block + [None] * (pad - pad // 2)
        ko_only = [("sub", s) for s, h in zip(subs, homes) if h not in e3s]
        if ko_only:
            gap = [None] if slots else []
            slots += gap + ko_only + gap
        n = max(len(slots), 1)
        return {key: np.pi / 2 - 2 * np.pi * j / n for j, key in enumerate(slots) if key is not None}

    @staticmethod
    def _radial_label(ax, angle, radius, text, **kw):
        """Text that starts at `radius` and reads outward along the spoke, never upside down."""
        deg = np.degrees(angle) % 360
        flip = 90 < deg < 270
        ax.text(radius * np.cos(angle), radius * np.sin(angle), text, rotation=deg - 180 if flip else deg,
                rotation_mode="anchor", ha="right" if flip else "left", va="center", **kw)

    def _draw_circular(self, ax, ko, ring, subs, pairs, label_size, ko_spokes, home_only):
        c = self.cfg
        ang = self._layer_angles(ring["gene"].tolist(), subs["gene"].tolist(), subs["home_E3"].tolist())
        xy = {k: ((R_E3 if k[0] == "E3" else R_SUB) * np.cos(a), (R_E3 if k[0] == "E3" else R_SUB) * np.sin(a))
              for k, a in ang.items()}
        if ko_spokes:                                                            # KO -> substrate (measured)
            for g, sc in zip(subs["gene"], subs["signed_log10P"]):
                x, y = xy[("sub", g)]
                ax.plot([0, x], [0, y], color=self._spoke_color(sc), lw=float(np.clip(abs(sc) * 0.4, 0.4, 2.5)),
                        alpha=0.35, zorder=1)
        for g, s, home in zip(subs["gene"], subs["string_name"], subs["home_E3"]):   # E3 -- substrate (STRING)
            for e3, e3_s in zip(ring["gene"], ring["string_name"]):
                if (e3_s, s) in pairs and (not home_only or e3 == home):
                    (x1, y1), (x2, y2) = xy[("E3", e3)], xy[("sub", g)]
                    ax.plot([x1, x2], [y1, y2], color=c.STRING_EDGE_COLOR, lw=0.8, ls=(0, (3, 2)), alpha=0.8, zorder=2)
        for g, sc in zip(ring["gene"], ring["signed_log10P"]):                  # KO -> E3 (measured)
            x, y = xy[("E3", g)]
            ax.plot([0, x], [0, y], color=self._spoke_color(sc), lw=float(np.clip(abs(sc) * 0.8, 0.5, 4)),
                    alpha=0.6, zorder=3)
        if c.SHOW_RING_GUIDES:
            for r in (R_E3, R_SUB):
                ax.add_patch(plt.Circle((0, 0), r, fill=False, ec=c.RING_GUIDE_COLOR, lw=1.2, alpha=0.7, zorder=3.5))
        self._draw_nodes(ax, ring, [xy[("E3", g)] for g in ring["gene"]], subs, [xy[("sub", g)] for g in subs["gene"]])
        pad = 0.07 + (0.02 if "n_evidence" in subs.columns else 0)
        halo = [pe.withStroke(linewidth=2.5, foreground="white")]
        for (kind, name), a in ang.items():
            if kind == "E3":
                self._radial_label(ax, a, R_E3 + pad, name, fontsize=label_size + 0.5, path_effects=halo, zorder=6)
            else:
                self._radial_label(ax, a, R_SUB + pad, name, fontsize=label_size, zorder=6)
        ax.text(0, 0, ko, ha="center", va="center", zorder=7, **KO_LABEL)
        ax.set_xlim(-1.6, 1.6)
        ax.set_ylim(-1.6, 1.6)
        ax.set_aspect("equal")
        ax.axis("off")

    def plot_layered_panels(self, layer_df, e3_df, pairs, kos=None, cols=4, panel_size=4.8, label_size=6.5,
                            title=None, save=None):
        """Rings view: KO in the middle, E3 hits on the inner ring, the top LAYER_TOP_N linked substrates outside."""
        shown = layer_df[layer_df["drawn_in_rings_view"]]
        if kos is None:
            kos = [k for k in self.ko_order if k in set(shown["KO"]) | set(e3_df["KO"])]
        if not kos:
            print("Nothing to plot.")
            return
        fig, axes = self._panel_grid(len(kos), cols, panel_size)
        for ax, ko in zip(axes, kos):
            ring, subs = e3_df[e3_df["KO"] == ko], shown[shown["KO"] == ko]
            self._draw_circular(ax, ko, ring, subs, pairs, label_size, ko_spokes=True, home_only=False)
            ax.set_title(f"{ko} KO\n{len(ring)} E3s · {len(subs)} of {int((layer_df['KO'] == ko).sum())} linked substrates",
                         fontsize=10)
        self._finish(fig, self._network_handles("rings"), title, save, layer_df)

    def plot_e3_mediated_panels(self, layer_df, e3_df, pairs, kos=None, cols=4, panel_size=4.8, label_size=6.5,
                                title=None, save=None):
        """E3-mediated view: as the rings view, but substrates connect only through E3s (no KO -> substrate spokes);
        substrates linked only to the KO are left out. The top E3_VIEW_TOP_N E3-linked substrates are drawn."""
        e3_linked = layer_df[layer_df["home_E3"] != ""]
        shown = e3_linked[e3_linked["rank_among_E3_linked"] <= self.cfg.E3_VIEW_TOP_N]
        if kos is None:
            kos = [k for k in self.ko_order if k in set(shown["KO"]) | set(e3_df["KO"])]
        if not kos:
            print("Nothing to plot.")
            return
        fig, axes = self._panel_grid(len(kos), cols, panel_size)
        for ax, ko in zip(axes, kos):
            ring, subs = e3_df[e3_df["KO"] == ko], shown[shown["KO"] == ko]
            self._draw_circular(ax, ko, ring, subs, pairs, label_size, ko_spokes=False,
                                home_only=self.cfg.E3_VIEW_HOME_ONLY)
            ax.set_title(f"{ko} KO\n{len(ring)} E3s · {len(subs)} of {int((e3_linked['KO'] == ko).sum())} E3-linked substrates",
                         fontsize=10)
        self._finish(fig, self._network_handles("E3"), title, save, layer_df)

    # ---------------------------------------- tree view ----------------------------------------
    @staticmethod
    def _tree_layout(ring, subs, hide_empty):
        """Breadth position of every E3 and substrate: substrates grouped under their home E3, the E3 in the middle
        of its group, a small gap between groups."""
        e3_pos, sub_pos, b = {}, {}, 0.0
        for e in ring["gene"]:
            kids = subs.loc[subs["home_E3"] == e, "gene"].tolist()
            if not kids and hide_empty:
                continue
            if kids:
                start = b
                for k in kids:
                    sub_pos[k] = b
                    b += 1
                e3_pos[e] = (start + b - 1) / 2
            else:
                e3_pos[e] = b
                b += 1
            b += 0.6
        ko_pos = (min(e3_pos.values()) + max(e3_pos.values())) / 2 if e3_pos else 0.0
        return ko_pos, e3_pos, sub_pos, max(b - 0.6, 1)

    def _tree_edge(self, ax, p0, p1, style, **kw):
        (x0, y0), (x1, y1) = p0, p1
        if style == "elbow" and self.cfg.TREE_ORIENTATION == "LR":
            xs, ys = [x0, (x0 + x1) / 2, (x0 + x1) / 2, x1], [y0, y0, y1, y1]
        elif style == "elbow":
            xs, ys = [x0, x0, x1, x1], [y0, (y0 + y1) / 2, (y0 + y1) / 2, y1]
        else:
            xs, ys = [x0, x1], [y0, y1]
        ax.plot(xs, ys, solid_capstyle="round", **kw)

    def _draw_tree(self, ax, ko, ring, subs, pairs, label_size, n_slots):
        c = self.cfg
        ko_b, e3_b, sub_b, _ = self._tree_layout(ring, subs, c.TREE_HIDE_EMPTY_E3)
        P = (lambda d, b: (d, -b)) if c.TREE_ORIENTATION == "LR" else (lambda d, b: (b, -d))
        ko_xy = P(0, ko_b)
        e3_xy = {e: P(1, b) for e, b in e3_b.items()}
        sub_xy = {g: P(2, b) for g, b in sub_b.items()}
        ring = ring[ring["gene"].isin(e3_xy)]
        subs = subs[subs["gene"].isin(sub_xy)]
        for g, s, home in zip(subs["gene"], subs["string_name"], subs["home_E3"]):     # E3 -> substrate (STRING)
            self._tree_edge(ax, e3_xy[home], sub_xy[g], c.TREE_EDGE_STYLE, color=c.STRING_EDGE_COLOR, lw=0.8,
                            ls=(0, (3, 2)), alpha=0.8, zorder=2)
            if c.TREE_SHOW_OTHER_E3_LINKS:
                for e3, e3_s in zip(ring["gene"], ring["string_name"]):
                    if e3 != home and (e3_s, s) in pairs:
                        self._tree_edge(ax, e3_xy[e3], sub_xy[g], "straight", color=c.STRING_EDGE_COLOR, lw=0.5,
                                        ls=(0, (1, 2)), alpha=0.35, zorder=1)
        for g, sc in zip(ring["gene"], ring["signed_log10P"]):                          # KO -> E3 (measured)
            self._tree_edge(ax, ko_xy, e3_xy[g], c.TREE_EDGE_STYLE, color=self._spoke_color(sc),
                            lw=float(np.clip(abs(sc) * 0.8, 0.5, 4)), alpha=0.6, zorder=3)
        self._draw_nodes(ax, ring, [e3_xy[g] for g in ring["gene"]], subs, [sub_xy[g] for g in subs["gene"]])
        biggest = max(self.evidence_sizes.values()) if "n_evidence" in subs.columns else c.LAYER_NODE_SIZE
        off = 0.6 * np.sqrt(biggest) + (c.RNA_BORDER_LW + c.RNA_RING_GAP if "RNA_call" in subs.columns else 0)
        halo = [pe.withStroke(linewidth=2.5, foreground="white")]
        lr = c.TREE_ORIENTATION == "LR"
        for g, (x, y) in e3_xy.items():
            kw = dict(xytext=(0, off), ha="center", va="bottom") if lr else dict(xytext=(-off, 0), ha="right", va="center")
            ax.annotate(g, (x, y), textcoords="offset points", fontsize=label_size + 0.5, path_effects=halo, zorder=6, **kw)
        for g, (x, y) in sub_xy.items():
            kw = (dict(xytext=(off, 0), ha="left", va="center") if lr
                  else dict(xytext=(0, -off), ha="center", va="top", rotation=90))
            ax.annotate(g, (x, y), textcoords="offset points", fontsize=label_size, zorder=6, **kw)
        ax.text(*ko_xy, ko, ha="center", va="center", zorder=7, **KO_LABEL)
        if lr:
            ax.set_xlim(-0.35, 2.75)
            ax.set_ylim(-(n_slots - 0.4), 0.9)
        else:
            ax.set_xlim(-0.9, n_slots - 0.4)
            ax.set_ylim(-2.75, 0.35)
        ax.axis("off")

    def plot_tree_panels(self, layer_df, e3_df, pairs, kos=None, cols=4, depth_size=5.0, label_size=6.5,
                         title=None, save=None):
        """Tree view: KO -> its E3 hits -> the substrates whose strongest E3 link is that E3 (top TREE_TOP_N)."""
        c = self.cfg
        e3_linked = layer_df[layer_df["home_E3"] != ""]
        shown = e3_linked[e3_linked["rank_among_E3_linked"] <= c.TREE_TOP_N]
        if kos is None:
            kos = [k for k in self.ko_order if k in set(shown["KO"]) | set(e3_df["KO"])]
        if not kos:
            print("Nothing to plot.")
            return
        per_ko = {ko: (e3_df[e3_df["KO"] == ko], shown[shown["KO"] == ko]) for ko in kos}
        n_slots = max(self._tree_layout(r, s, c.TREE_HIDE_EMPTY_E3)[3] for r, s in per_ko.values())   # same spacing everywhere
        slot = c.EVIDENCE_TREE_SLOT if "n_evidence" in layer_df.columns else c.TREE_SLOT
        breadth = slot * n_slots + 1.0
        w, h = (depth_size, breadth) if c.TREE_ORIENTATION == "LR" else (breadth, depth_size)
        rows = int(np.ceil(len(kos) / cols))
        fig, axes = plt.subplots(rows, cols, figsize=(cols * w, rows * h), constrained_layout=True, squeeze=False)
        axes = axes.ravel()
        for ax in axes[len(kos):]:
            ax.remove()
        for ax, ko in zip(axes, kos):
            ring, subs = per_ko[ko]
            self._draw_tree(ax, ko, ring, subs, pairs, label_size, n_slots)
            ax.set_title(f"{ko} KO\n{len(ring)} E3s · {len(subs)} of {int((e3_linked['KO'] == ko).sum())} E3-linked substrates",
                         fontsize=10)
        self._finish(fig, self._network_handles("tree"), title, save, layer_df)

    # ---------------------------------------- all three views ----------------------------------------
    def plot_network_views(self, layer_df, e3_df, pairs, step, stage):
        """Draw and save the three network views for all KOs and for ZOOM_KO."""
        c = self.cfg
        head = (f"E3s {describe(c.E3_CUTOFFS)}  |  substrates {describe(c.SUB_CUTOFFS)}  |  STRING score ≥ {c.STRING_MIN_SCORE}"
                f"  |  {stage}")
        zoom = [c.ZOOM_KO] if c.ZOOM_KO in self.ko_order else []
        for key, method, name, size_all, size_zoom in NETWORK_VIEWS:
            fn = getattr(self, method)
            fn(layer_df, e3_df, pairs, cols=4, title=f"{name}\n{head}",
               save=(step, f"fig_network_{key}_allKOs.pdf", f"{name}, all KOs ({stage})"), **size_all)
            for ko in zoom:
                fn(layer_df, e3_df, pairs, kos=[ko], cols=1,
                   save=(step, f"fig_network_{key}_{ko}.pdf", f"{name}, {ko} KO ({stage})"), **size_zoom)
