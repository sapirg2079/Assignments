from __future__ import annotations

from pathlib import Path
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from Bio.SeqRecord import SeqRecord
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

from .alignment import AlignmentOutput, compare_sequences
from .analyzer import ProteinProperties, analyze_records
from .config import AppConfig, load_config
from .ncbi_client import ProteinSearchResult, fetch_fasta_records, search_proteins
from .plots import (
    build_aa_composition_figure,
    build_identity_matrix_figure,
    build_properties_figure,
    export_fasta,
    export_properties_csv,
    save_figure_png,
)


class ProteinAnalyzerApp:
    def __init__(self, root: tk.Tk, config: AppConfig | None = None) -> None:
        self.root = root
        self.root.title("NCBI Protein Search & Analyzer")
        self.root.geometry("1180x780")

        self.config = config or load_config()
        self.search_results: list[ProteinSearchResult] = []
        self.fetched_records: list[SeqRecord] = []
        self.analyzed_props: list[ProteinProperties] = []
        self.alignment_out: AlignmentOutput | None = None

        self._active_canvas: FigureCanvasTkAgg | None = None
        self._build_ui()

    def _build_ui(self) -> None:
        main_frame = ttk.Frame(self.root, padding=10)
        main_frame.pack(fill=tk.BOTH, expand=True)

        # --- Search & Filter Panel ---
        search_box = ttk.LabelFrame(main_frame, text="1. Search & Filter NCBI Proteins", padding=8)
        search_box.pack(fill=tk.X)

        ttk.Label(search_box, text="Query:").grid(row=0, column=0, sticky=tk.W, padx=(0, 4))
        self.query_var = tk.StringVar(value="gasdermin")
        ttk.Entry(search_box, textvariable=self.query_var, width=24).grid(row=0, column=1, padx=4)

        ttk.Label(search_box, text="Organism:").grid(row=0, column=2, sticky=tk.W, padx=(8, 4))
        self.organism_var = tk.StringVar(value="Bacteria")
        ttk.Entry(search_box, textvariable=self.organism_var, width=20).grid(row=0, column=3, padx=4)

        self.refseq_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(search_box, text="RefSeq only", variable=self.refseq_var).grid(
            row=0, column=4, padx=8
        )

        ttk.Label(search_box, text="Min len:").grid(row=0, column=5, sticky=tk.W, padx=(6, 2))
        self.min_len_var = tk.StringVar(value="")
        ttk.Entry(search_box, textvariable=self.min_len_var, width=7).grid(row=0, column=6, padx=2)

        ttk.Label(search_box, text="Max len:").grid(row=0, column=7, sticky=tk.W, padx=(6, 2))
        self.max_len_var = tk.StringVar(value="")
        ttk.Entry(search_box, textvariable=self.max_len_var, width=7).grid(row=0, column=8, padx=2)

        ttk.Label(search_box, text="Max hits:").grid(row=0, column=9, sticky=tk.W, padx=(6, 2))
        self.retmax_var = tk.StringVar(value="20")
        ttk.Entry(search_box, textvariable=self.retmax_var, width=6).grid(row=0, column=10, padx=2)

        self.search_btn = ttk.Button(search_box, text="Search", command=self._on_search_click)
        self.search_btn.grid(row=0, column=11, padx=(10, 0))

        # --- Results Table & Selection Actions ---
        results_box = ttk.LabelFrame(main_frame, text="2. Search Results & Sequence Selection", padding=8)
        results_box.pack(fill=tk.BOTH, expand=False, pady=(8, 8))

        cols = ("accession", "title", "organism", "length")
        self.results_tree = ttk.Treeview(
            results_box, columns=cols, show="headings", height=7, selectmode="extended"
        )
        self.results_tree.heading("accession", text="Accession / ID")
        self.results_tree.heading("title", text="Title")
        self.results_tree.heading("organism", text="Organism")
        self.results_tree.heading("length", text="Length (aa)")

        self.results_tree.column("accession", width=150, anchor=tk.W)
        self.results_tree.column("title", width=560, anchor=tk.W)
        self.results_tree.column("organism", width=220, anchor=tk.W)
        self.results_tree.column("length", width=95, anchor=tk.E)

        tree_scroll = ttk.Scrollbar(results_box, orient=tk.VERTICAL, command=self.results_tree.yview)
        self.results_tree.configure(yscrollcommand=tree_scroll.set)
        self.results_tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        tree_scroll.pack(side=tk.RIGHT, fill=tk.Y)

        action_bar = ttk.Frame(main_frame)
        action_bar.pack(fill=tk.X, pady=(0, 8))

        ttk.Button(action_bar, text="Select All", command=self._select_all_results).pack(
            side=tk.LEFT, padx=(0, 6)
        )
        self.analyze_btn = ttk.Button(
            action_bar,
            text="Download Selected & Analyze / Compare",
            command=self._on_fetch_and_analyze_click,
        )
        self.analyze_btn.pack(side=tk.LEFT, padx=(0, 12))

        ttk.Button(action_bar, text="Export CSV", command=self._on_export_csv).pack(
            side=tk.LEFT, padx=3
        )
        ttk.Button(action_bar, text="Export FASTA", command=self._on_export_fasta).pack(
            side=tk.LEFT, padx=3
        )
        ttk.Button(action_bar, text="Export Active Plot PNG", command=self._on_export_png).pack(
            side=tk.LEFT, padx=3
        )

        # --- Notebook Tabs: Properties Table & Plots ---
        self.notebook = ttk.Notebook(main_frame)
        self.notebook.pack(fill=tk.BOTH, expand=True)

        # Tab 1: Physicochemical Properties Table
        props_tab = ttk.Frame(self.notebook, padding=6)
        self.notebook.add(props_tab, text="Physicochemical Properties")

        p_cols = ("record_id", "length", "mw_kda", "pi", "gravy", "approx", "ambig")
        self.props_tree = ttk.Treeview(props_tab, columns=p_cols, show="headings", height=12)
        self.props_tree.heading("record_id", text="Record ID")
        self.props_tree.heading("length", text="Length")
        self.props_tree.heading("mw_kda", text="MW (kDa)")
        self.props_tree.heading("pi", text="pI")
        self.props_tree.heading("gravy", text="GRAVY")
        self.props_tree.heading("approx", text="Approximate")
        self.props_tree.heading("ambig", text="Non-std count")

        for c in p_cols:
            self.props_tree.column(c, width=120, anchor=tk.CENTER if c != "record_id" else tk.W)

        self.props_tree.pack(fill=tk.BOTH, expand=True)

        # Tab 2: Plots & Sequence Comparison
        plots_tab = ttk.Frame(self.notebook, padding=6)
        self.notebook.add(plots_tab, text="Plots & Comparison")

        plot_controls = ttk.Frame(plots_tab)
        plot_controls.pack(fill=tk.X, pady=(0, 6))

        ttk.Button(
            plot_controls, text="Plot Properties", command=lambda: self._render_plot("properties")
        ).pack(side=tk.LEFT, padx=3)
        ttk.Button(
            plot_controls, text="Plot AA Composition", command=lambda: self._render_plot("aa")
        ).pack(side=tk.LEFT, padx=3)
        ttk.Button(
            plot_controls, text="Plot Identity Matrix", command=lambda: self._render_plot("matrix")
        ).pack(side=tk.LEFT, padx=3)

        self.alignment_info_var = tk.StringVar(value="Comparison: not run yet")
        ttk.Label(plot_controls, textvariable=self.alignment_info_var).pack(side=tk.RIGHT, padx=8)

        self.plot_container = ttk.Frame(plots_tab)
        self.plot_container.pack(fill=tk.BOTH, expand=True)

        # --- Status Bar ---
        self.status_var = tk.StringVar(value="Ready.")
        ttk.Label(main_frame, textvariable=self.status_var, relief=tk.SUNKEN, anchor=tk.W).pack(
            fill=tk.X, pady=(6, 0)
        )

    def _parse_optional_int(self, raw: str, field_name: str) -> int | None:
        cleaned = raw.strip()
        if not cleaned:
            return None
        try:
            val = int(cleaned)
            if val < 0:
                raise ValueError()
            return val
        except ValueError:
            raise ValueError(f"{field_name} must be a non-negative integer.")

    def _on_search_click(self) -> None:
        query = self.query_var.get().strip()
        if not query:
            messagebox.showwarning("Missing Query", "Please enter a protein search query.")
            return

        try:
            min_len = self._parse_optional_int(self.min_len_var.get(), "Min len")
            max_len = self._parse_optional_int(self.max_len_var.get(), "Max len")
            retmax = self._parse_optional_int(self.retmax_var.get(), "Max hits") or 20
        except ValueError as exc:
            messagebox.showerror("Invalid Input", str(exc))
            return

        organism = self.organism_var.get().strip() or None
        refseq_only = self.refseq_var.get()

        self.search_btn.configure(state=tk.DISABLED)
        self.status_var.set("Searching NCBI Protein...")

        def worker() -> None:
            try:
                results = search_proteins(
                    self.config,
                    query=query,
                    organism=organism,
                    refseq_only=refseq_only,
                    min_length=min_len,
                    max_length=max_len,
                    retmax=retmax,
                )
                self.root.after(0, lambda: self._populate_search_results(results))
            except Exception as exc:
                self.root.after(0, lambda: self._on_worker_error("Search failed", exc))

        threading.Thread(target=worker, daemon=True).start()

    def _populate_search_results(self, results: list[ProteinSearchResult]) -> None:
        self.search_btn.configure(state=tk.NORMAL)
        self.search_results = results
        self.results_tree.delete(*self.results_tree.get_children())

        for item in results:
            self.results_tree.insert(
                "",
                tk.END,
                iid=item.uid,
                values=(item.accession, item.title, item.organism, item.length),
            )

        self.status_var.set(f"Found {len(results)} protein record(s). Select rows to analyze.")

    def _select_all_results(self) -> None:
        all_ids = self.results_tree.get_children()
        if all_ids:
            self.results_tree.selection_set(all_ids)

    def _on_fetch_and_analyze_click(self) -> None:
        selected_uids = list(self.results_tree.selection())
        if not selected_uids:
            messagebox.showwarning("No Selection", "Please select one or more rows from the results.")
            return

        self.analyze_btn.configure(state=tk.DISABLED)
        self.status_var.set(f"Downloading {len(selected_uids)} FASTA record(s) and analyzing...")

        def worker() -> None:
            try:
                records = fetch_fasta_records(self.config, selected_uids)
                props = analyze_records(records)
                align_out = compare_sequences(records, config=self.config)
                self.root.after(
                    0, lambda: self._populate_analysis(records, props, align_out)
                )
            except Exception as exc:
                self.root.after(0, lambda: self._on_worker_error("Analysis failed", exc))

        threading.Thread(target=worker, daemon=True).start()

    def _populate_analysis(
        self,
        records: list[SeqRecord],
        props: list[ProteinProperties],
        align_out: AlignmentOutput,
    ) -> None:
        self.analyze_btn.configure(state=tk.NORMAL)
        self.fetched_records = records
        self.analyzed_props = props
        self.alignment_out = align_out

        self.props_tree.delete(*self.props_tree.get_children())
        for p in props:
            self.props_tree.insert(
                "",
                tk.END,
                values=(
                    p.record_id,
                    p.length,
                    p.molecular_weight_kda if p.molecular_weight_kda is not None else "N/A",
                    p.isoelectric_point if p.isoelectric_point is not None else "N/A",
                    p.gravy if p.gravy is not None else "N/A",
                    "Yes (*)" if p.is_approximate else "No",
                    p.ambiguous_count,
                ),
            )

        dup_summary = ", ".join(
            f"{g.representative_id} (x{len(g.member_ids)})"
            for g in align_out.groups
            if len(g.member_ids) > 1
        )
        extra = f" | Duplicates grouped: {dup_summary}" if dup_summary else ""
        self.alignment_info_var.set(
            f"Method: {align_out.method_used} | Unique groups: {len(align_out.groups)}{extra}"
        )

        self._render_plot("properties")
        self.status_var.set(
            f"Analyzed {len(props)} sequence(s) using {align_out.method_used}."
        )

    def _render_plot(self, mode: str) -> None:
        for child in self.plot_container.winfo_children():
            child.destroy()

        if mode == "aa":
            fig = build_aa_composition_figure(self.analyzed_props)
        elif mode == "matrix" and self.alignment_out is not None:
            fig = build_identity_matrix_figure(self.alignment_out)
        else:
            fig = build_properties_figure(self.analyzed_props)

        self._current_fig = fig
        canvas = FigureCanvasTkAgg(fig, master=self.plot_container)
        canvas.draw()
        canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self._active_canvas = canvas

    def _on_export_csv(self) -> None:
        if not self.analyzed_props:
            messagebox.showinfo("Nothing to Export", "Analyze sequences first before exporting CSV.")
            return
        out_file = filedialog.asksaveasfilename(
            defaultextension=".csv",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")],
            initialfile="protein_properties.csv",
        )
        if not out_file:
            return
        saved = export_properties_csv(self.analyzed_props, Path(out_file))
        self.status_var.set(f"Exported CSV to {saved}")

    def _on_export_fasta(self) -> None:
        if not self.fetched_records:
            messagebox.showinfo("Nothing to Export", "Download sequences first before exporting FASTA.")
            return
        out_file = filedialog.asksaveasfilename(
            defaultextension=".fasta",
            filetypes=[("FASTA files", "*.fasta *.fa"), ("All files", "*.*")],
            initialfile="selected_proteins.fasta",
        )
        if not out_file:
            return
        saved = export_fasta(self.fetched_records, Path(out_file))
        self.status_var.set(f"Exported FASTA to {saved}")

    def _on_export_png(self) -> None:
        fig = getattr(self, "_current_fig", None)
        if fig is None:
            messagebox.showinfo("Nothing to Export", "Generate a plot first before exporting PNG.")
            return
        out_file = filedialog.asksaveasfilename(
            defaultextension=".png",
            filetypes=[("PNG images", "*.png"), ("All files", "*.*")],
            initialfile="protein_plot.png",
        )
        if not out_file:
            return
        saved = save_figure_png(fig, Path(out_file))
        self.status_var.set(f"Exported PNG to {saved}")

    def _on_worker_error(self, title: str, exc: Exception) -> None:
        self.search_btn.configure(state=tk.NORMAL)
        self.analyze_btn.configure(state=tk.NORMAL)
        self.status_var.set(f"{title}: {exc}")
        messagebox.showerror(title, str(exc))