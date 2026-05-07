# gui.py
# Tkinter desktop GUI for the DNA & RNA Sequence Analyzer

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
from PIL import Image, ImageTk
import threading
import os

from biology import (
    clean_sequence, detect_sequence, transcribe,
    translate, build_polypeptide, characterise_protein, lookup_uniprot
)
from database import init_database, save_analysis, get_all_records, delete_record


class DNAAnalyzerGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("🧬 DNA & RNA Sequence Analyzer — CSC 442")
        self.root.geometry("1100x750")
        self.root.configure(bg='#0d1117')

        init_database()

        # State variables
        self.username_var  = tk.StringVar()
        self.strand_var    = tk.StringVar(value='non-template')
        self.seq_type_detected = None
        self.mrna_result   = None
        self.amino_acids   = []
        self.image_path    = None

        self._build_ui()

    # ──────────────────────────────────────────────────────────
    # UI CONSTRUCTION
    # ──────────────────────────────────────────────────────────
    def _build_ui(self):
        # ── Header ──────────────────────────────────────────
        header = tk.Frame(self.root, bg='#161b22', height=60)
        header.pack(fill='x')
        header.pack_propagate(False)
        tk.Label(header,
                 text="🧬  DNA & RNA Sequence Analyzer",
                 font=('Courier', 18, 'bold'),
                 bg='#161b22', fg='#58a6ff').pack(pady=15)

        # ── Main layout: left panel + right results ──────────
        main = tk.Frame(self.root, bg='#0d1117')
        main.pack(fill='both', expand=True, padx=15, pady=10)

        left  = tk.Frame(main, bg='#161b22', width=400, relief='flat', bd=1)
        right = tk.Frame(main, bg='#0d1117')
        left.grid(row=0, column=0, sticky='nsew', padx=(0, 10))
        right.grid(row=0, column=1, sticky='nsew')
        main.grid_columnconfigure(0, weight=2)
        main.grid_columnconfigure(1, weight=3)
        main.grid_rowconfigure(0, weight=1)
        left.grid_propagate(False)

        self._build_left_panel(left)
        self._build_right_panel(right)

    def _build_left_panel(self, parent):
        """Left panel: all inputs."""
        pad = {'padx': 12, 'pady': 4}

        # Username
        self._label(parent, "USERNAME").pack(anchor='w', **pad)
        tk.Entry(parent, textvariable=self.username_var,
                 font=('Courier', 11), bg='#0d1117', fg='#c9d1d9',
                 insertbackground='white', relief='flat',
                 highlightbackground='#30363d', highlightthickness=1
                 ).pack(fill='x', **pad)

        self._divider(parent)

        # Sequence input label + file buttons
        self._label(parent, "SEQUENCE INPUT").pack(anchor='w', **pad)

        btn_row = tk.Frame(parent, bg='#161b22')
        btn_row.pack(fill='x', **pad)
        self._btn(btn_row, "📁 Upload File",   self._upload_file,  '#1f6feb').pack(side='left', padx=(0,6))
        self._btn(btn_row, "🧹 Clear",         self._clear_input,  '#6e7681').pack(side='left')

        # Sequence textarea
        self.seq_text = scrolledtext.ScrolledText(
            parent, height=8, font=('Courier', 11),
            bg='#0d1117', fg='#7ee787', insertbackground='white',
            relief='flat', highlightbackground='#30363d', highlightthickness=1,
            wrap='word'
        )
        self.seq_text.pack(fill='x', **pad)
        self.seq_text.insert('1.0', 'Paste or type your DNA/RNA sequence here...\n\n'
                                    'Also accepts FASTA format.\nDrag-and-drop: use Upload File button.')
        self.seq_text.bind('<FocusIn>', self._clear_placeholder)

        # Image upload
        self._divider(parent)
        self._label(parent, "SPECIMEN IMAGE (OPTIONAL)").pack(anchor='w', **pad)
        self._btn(parent, "📷 Upload Image", self._upload_image, '#1f6feb').pack(anchor='w', **pad)
        self.image_preview = tk.Label(parent, bg='#161b22', fg='#6e7681',
                                      text='No image selected', font=('Courier', 9))
        self.image_preview.pack(**pad)

        # Strand selector (hidden until DNA detected)
        self._divider(parent)
        self.strand_frame = tk.Frame(parent, bg='#161b22')
        self.strand_frame.pack(fill='x', **pad)
        self._label(self.strand_frame, "DNA STRAND TYPE").pack(anchor='w')
        tk.Radiobutton(self.strand_frame, text='Non-Template Strand (Coding / Sense)',
                       variable=self.strand_var, value='non-template',
                       bg='#161b22', fg='#c9d1d9', selectcolor='#0d1117',
                       font=('Courier', 10), activebackground='#161b22'
                       ).pack(anchor='w')
        tk.Radiobutton(self.strand_frame, text='Template Strand (Antisense)',
                       variable=self.strand_var, value='template',
                       bg='#161b22', fg='#c9d1d9', selectcolor='#0d1117',
                       font=('Courier', 10), activebackground='#161b22'
                       ).pack(anchor='w')
        self.strand_frame.pack_forget()  # Hidden by default

        # Analyse button
        self._divider(parent)
        self._btn(parent, "⚡  ANALYSE SEQUENCE", self._run_analysis,
                  '#238636', font=('Courier', 13, 'bold'), height=2
                  ).pack(fill='x', **pad)

        # View history button
        self._btn(parent, "📚 View Analysis History", self._open_history,
                  '#30363d').pack(fill='x', **pad)

    def _build_right_panel(self, parent):
        """Right panel: scrollable results area."""
        canvas = tk.Canvas(parent, bg='#0d1117', highlightthickness=0)
        scrollbar = ttk.Scrollbar(parent, orient='vertical', command=canvas.yview)
        self.results_frame = tk.Frame(canvas, bg='#0d1117')

        self.results_frame.bind('<Configure>',
            lambda e: canvas.configure(scrollregion=canvas.bbox('all')))

        canvas.create_window((0, 0), window=self.results_frame, anchor='nw')
        canvas.configure(yscrollcommand=scrollbar.set)

        canvas.pack(side='left', fill='both', expand=True)
        scrollbar.pack(side='right', fill='y')

        # Mouse scroll
        canvas.bind_all('<MouseWheel>', lambda e: canvas.yview_scroll(-1*(e.delta//120), 'units'))

        self._show_placeholder_results()

    def _show_placeholder_results(self):
        tk.Label(self.results_frame,
                 text="Results will appear here after analysis.",
                 font=('Courier', 11), bg='#0d1117', fg='#6e7681'
                 ).pack(pady=40)

    # ──────────────────────────────────────────────────────────
    # WIDGET HELPERS
    # ──────────────────────────────────────────────────────────
    def _label(self, parent, text):
        return tk.Label(parent, text=text, font=('Courier', 9, 'bold'),
                        bg=parent['bg'], fg='#8b949e')

    def _btn(self, parent, text, command, color, font=('Courier', 10), height=1):
        return tk.Button(parent, text=text, command=command,
                         bg=color, fg='white', font=font,
                         relief='flat', cursor='hand2',
                         activebackground=color, height=height,
                         padx=10)

    def _divider(self, parent):
        tk.Frame(parent, bg='#30363d', height=1).pack(fill='x', padx=12, pady=8)

    def _result_card(self, title, icon=''):
        """Creates a styled result card in the results panel."""
        card = tk.Frame(self.results_frame, bg='#161b22',
                        highlightbackground='#30363d', highlightthickness=1)
        card.pack(fill='x', padx=8, pady=6)

        header = tk.Frame(card, bg='#21262d')
        header.pack(fill='x')
        tk.Label(header, text=f"{icon}  {title}",
                 font=('Courier', 11, 'bold'), bg='#21262d', fg='#58a6ff',
                 padx=12, pady=8).pack(anchor='w')

        body = tk.Frame(card, bg='#161b22')
        body.pack(fill='x', padx=12, pady=10)
        return body

    def _seq_display(self, parent, label, sequence, color='#7ee787'):
        tk.Label(parent, text=label, font=('Courier', 8, 'bold'),
                 bg='#161b22', fg='#8b949e').pack(anchor='w')
        box = tk.Text(parent, font=('Courier', 10), bg='#0d1117', fg=color,
                      height=3, relief='flat', wrap='char',
                      highlightbackground='#30363d', highlightthickness=1)
        box.insert('1.0', sequence)
        box.config(state='disabled')
        box.pack(fill='x', pady=(2, 8))

    def _explanation_box(self, parent, text):
        tk.Label(parent, text="💬 Explanation", font=('Courier', 9, 'bold'),
                 bg='#161b22', fg='#8b949e').pack(anchor='w', pady=(6, 2))
        box = tk.Text(parent, font=('Courier', 9), bg='#0d1117', fg='#8b949e',
                      height=4, relief='flat', wrap='word',
                      highlightbackground='#21262d', highlightthickness=1)
        box.insert('1.0', text)
        box.config(state='disabled')
        box.pack(fill='x')

    # ──────────────────────────────────────────────────────────
    # INPUT HANDLERS
    # ──────────────────────────────────────────────────────────
    def _clear_placeholder(self, event):
        current = self.seq_text.get('1.0', 'end-1c')
        if current.startswith('Paste or type'):
            self.seq_text.delete('1.0', 'end')

    def _clear_input(self):
        self.seq_text.delete('1.0', 'end')

    def _upload_file(self):
        filepath = filedialog.askopenfilename(
            title="Select sequence file",
            filetypes=[("Text/FASTA files", "*.txt *.fasta *.fa *.seq"),
                       ("All files", "*.*")]
        )
        if filepath:
            with open(filepath, 'r') as f:
                content = f.read()
            self.seq_text.delete('1.0', 'end')
            self.seq_text.insert('1.0', content)
            messagebox.showinfo("File Loaded", f"Loaded: {os.path.basename(filepath)}")

    def _upload_image(self):
        filepath = filedialog.askopenfilename(
            title="Select specimen image",
            filetypes=[("Image files", "*.jpg *.jpeg *.png *.bmp *.gif"),
                       ("All files", "*.*")]
        )
        if filepath:
            self.image_path = filepath
            img = Image.open(filepath)
            img.thumbnail((200, 120))
            photo = ImageTk.PhotoImage(img)
            self.image_preview.config(image=photo,
                                      text=os.path.basename(filepath))
            self.image_preview.image = photo

    # ──────────────────────────────────────────────────────────
    # MAIN ANALYSIS
    # ──────────────────────────────────────────────────────────
    def _run_analysis(self):
        username = self.username_var.get().strip()
        if not username:
            messagebox.showerror("Missing Username", "Please enter your username before analysing.")
            return

        raw = self.seq_text.get('1.0', 'end-1c').strip()
        if not raw or raw.startswith('Paste or type'):
            messagebox.showerror("No Sequence", "Please enter or upload a sequence.")
            return

        seq = clean_sequence(raw)

        # Clear previous results
        for widget in self.results_frame.winfo_children():
            widget.destroy()

        # Detection
        detection = detect_sequence(seq)
        self._render_detection(seq, detection)

        if not detection.get('valid'):
            return

        self.seq_type_detected = detection['type']

        # Show strand selector only for DNA
        if self.seq_type_detected == 'DNA':
            self.strand_frame.pack(fill='x', padx=12, pady=4)
        else:
            self.strand_frame.pack_forget()

        # Transcription
        trans_result = transcribe(seq, self.strand_var.get(), self.seq_type_detected)
        self.mrna_result = trans_result['mrna']
        self._render_transcription(seq, trans_result)

        # Translation
        trans_data = translate(self.mrna_result)
        self.amino_acids = trans_data['amino_acids']
        self._render_translation(trans_data)

        # Polypeptide chain
        poly_data = build_polypeptide(self.amino_acids)
        self._render_polypeptide(poly_data)

        # Protein characterisation
        prot_data = characterise_protein(self.amino_acids)
        self._render_protein(prot_data)

        # Save to database
        save_analysis(
            username=username,
            input_seq=seq,
            seq_type=self.seq_type_detected,
            mrna=self.mrna_result,
            amino_acids=self.amino_acids,
            protein_seq=prot_data['one_letter_seq'] if prot_data else ''
        )

        # Database lookup in background thread (so GUI doesn't freeze)
        threading.Thread(target=self._do_db_lookup,
                         args=(prot_data['one_letter_seq'] if prot_data else '',),
                         daemon=True).start()

    # ──────────────────────────────────────────────────────────
    # RENDER FUNCTIONS — each step gets its own card
    # ──────────────────────────────────────────────────────────
    def _render_detection(self, seq, detection):
        body = self._result_card("Step 1 — Sequence Detection", "🔍")

        if not detection.get('valid'):
            tk.Label(body, text=f"❌ INVALID SEQUENCE",
                     font=('Courier', 11, 'bold'), bg='#161b22', fg='#f85149'
                     ).pack(anchor='w')
            tk.Label(body, text=detection['reason'], wraplength=500,
                     font=('Courier', 10), bg='#161b22', fg='#8b949e', justify='left'
                     ).pack(anchor='w', pady=4)
            return

        badge_color = '#388bfd' if detection['type'] == 'DNA' else '#f78166'
        tk.Label(body, text=f"✅  {detection['type']} DETECTED",
                 font=('Courier', 12, 'bold'), bg='#161b22', fg=badge_color
                 ).pack(anchor='w', pady=(0, 8))

        # Composition stats
        comp_frame = tk.Frame(body, bg='#161b22')
        comp_frame.pack(anchor='w', pady=(0, 8))
        for base, count in detection['composition'].items():
            colors = {'A': '#388bfd', 'T': '#f78166', 'U': '#f78166', 'G': '#7ee787', 'C': '#d2a8ff'}
            box = tk.Frame(comp_frame, bg='#0d1117',
                           highlightbackground='#30363d', highlightthickness=1)
            box.pack(side='left', padx=4, ipadx=8, ipady=4)
            tk.Label(box, text=str(count), font=('Courier', 14, 'bold'),
                     bg='#0d1117', fg=colors.get(base, '#c9d1d9')).pack()
            tk.Label(box, text=base, font=('Courier', 9),
                     bg='#0d1117', fg='#8b949e').pack()

        tk.Label(body, text=f"Length: {detection['length']} bases    GC Content: {detection['gc_content']}%",
                 font=('Courier', 10), bg='#161b22', fg='#8b949e').pack(anchor='w', pady=(0, 6))

        self._seq_display(body, "YOUR SEQUENCE", seq)
        self._explanation_box(body, detection['explanation'])

    def _render_transcription(self, seq, result):
        body = self._result_card("Step 2 — Transcription → mRNA", "📝")
        self._seq_display(body, "INPUT SEQUENCE", seq, '#8b949e')
        self._seq_display(body, "mRNA PRODUCED", result['mrna'], '#388bfd')
        self._explanation_box(body, result['explanation'])

    def _render_translation(self, data):
        body = self._result_card("Step 3 — Translation (Codon Reading)", "⚙️")

        if not data['found_start']:
            tk.Label(body, text="⚠️ No AUG start codon found. Translating from position 0.",
                     font=('Courier', 9), bg='#161b22', fg='#d29922').pack(anchor='w', pady=4)

        # Codon grid
        grid = tk.Frame(body, bg='#161b22')
        grid.pack(fill='x', pady=6)

        for idx, c in enumerate(data['codons']):
            col = idx % 6
            row = idx // 6

            if c['is_start']:
                fg, border = '#7ee787', '#238636'
            elif c['is_stop']:
                fg, border = '#f85149', '#da3633'
            else:
                fg, border = '#58a6ff', '#30363d'

            box = tk.Frame(grid, bg='#0d1117',
                           highlightbackground=border, highlightthickness=1)
            box.grid(row=row, column=col, padx=3, pady=3, ipadx=6, ipady=4)
            tk.Label(box, text=c['codon'], font=('Courier', 11, 'bold'),
                     bg='#0d1117', fg=fg).pack()
            tk.Label(box, text=c['amino_acid'][:10], font=('Courier', 7),
                     bg='#0d1117', fg='#8b949e').pack()
            if c['is_start']:
                tk.Label(box, text='▶ START', font=('Courier', 7),
                         bg='#0d1117', fg='#7ee787').pack()
            if c['is_stop']:
                tk.Label(box, text='⏹ STOP', font=('Courier', 7),
                         bg='#0d1117', fg='#f85149').pack()

        self._explanation_box(body, data['explanation'])

    def _render_polypeptide(self, data):
        body = self._result_card("Step 4 — Polypeptide Chain (Amino Acids)", "🔗")

        if not data['chain']:
            tk.Label(body, text="No amino acids produced.",
                     font=('Courier', 10), bg='#161b22', fg='#f85149').pack()
            return

        tk.Label(body,
                 text=f"Total: {data['total']} amino acid(s)    Unique types: {data['unique_types']}",
                 font=('Courier', 10), bg='#161b22', fg='#8b949e').pack(anchor='w', pady=(0, 8))

        # Chain display
        chain_frame = tk.Frame(body, bg='#161b22')
        chain_frame.pack(fill='x')

        for i, aa in enumerate(data['chain']):
            pill = tk.Frame(chain_frame, bg='#0d1117',
                            highlightbackground='#30363d', highlightthickness=1)
            pill.pack(side='left', padx=3, pady=2)
            tk.Label(pill, text=aa['name'], font=('Courier', 8, 'bold'),
                     bg='#0d1117', fg='#c9d1d9', padx=6, pady=2).pack()
            tk.Label(pill, text=f"{aa['three']} · {aa['one']}",
                     font=('Courier', 7), bg='#0d1117', fg='#8b949e', pady=2).pack()

            if i < len(data['chain']) - 1:
                tk.Label(chain_frame, text='→', font=('Courier', 10),
                         bg='#161b22', fg='#30363d').pack(side='left')

        self._explanation_box(body, data['explanation'])

    def _render_protein(self, data):
        body = self._result_card("Step 5 — Protein Characterisation & Database Lookup", "🧪")

        if not data:
            tk.Label(body, text="No protein produced.",
                     font=('Courier', 10), bg='#161b22', fg='#f85149').pack()
            return

        # Properties
        props = [
            ("Total amino acids",  str(data['total'])),
            ("Unique types",       str(data['unique_types'])),
            ("Charge character",   data['charge']),
            ("Most common AA",     f"{data['most_common'][0]} (×{data['most_common'][1]})"),
            ("Hydrophobic AAs",    str(data['hydrophobic_count'])),
            ("Acidic AAs",         str(data['acidic_count'])),
            ("Basic AAs",          str(data['basic_count'])),
        ]

        props_frame = tk.Frame(body, bg='#161b22')
        props_frame.pack(fill='x', pady=(0, 8))
        for i, (key, val) in enumerate(props):
            r, c = divmod(i, 2)
            box = tk.Frame(props_frame, bg='#0d1117',
                           highlightbackground='#30363d', highlightthickness=1)
            box.grid(row=r, column=c, padx=4, pady=3, sticky='ew', ipadx=8, ipady=4)
            tk.Label(box, text=key, font=('Courier', 8), bg='#0d1117', fg='#8b949e').pack(anchor='w')
            tk.Label(box, text=val, font=('Courier', 10, 'bold'),
                     bg='#0d1117', fg='#c9d1d9').pack(anchor='w')
        props_frame.grid_columnconfigure(0, weight=1)
        props_frame.grid_columnconfigure(1, weight=1)

        self._seq_display(body, "ONE-LETTER PROTEIN SEQUENCE", data['one_letter_seq'], '#d2a8ff')
        self._explanation_box(body, data['explanation'])

        # Placeholder for DB results — filled by background thread
        tk.Label(body, text="🔬 UniProt Database Results",
                 font=('Courier', 10, 'bold'), bg='#161b22', fg='#8b949e').pack(anchor='w', pady=(12,4))
        self.db_results_frame = tk.Frame(body, bg='#161b22')
        self.db_results_frame.pack(fill='x')
        tk.Label(self.db_results_frame, text="Querying UniProt...",
                 font=('Courier', 9, 'italic'), bg='#161b22', fg='#6e7681').pack(anchor='w')

    def _do_db_lookup(self, one_letter_seq):
        """Runs in a background thread so the GUI stays responsive."""
        result = lookup_uniprot(one_letter_seq)
        # Schedule UI update on the main thread
        self.root.after(0, self._render_db_results, result)

    def _render_db_results(self, result):
        # Clear the "Querying..." label
        for w in self.db_results_frame.winfo_children():
            w.destroy()

        if not result.get('success'):
            tk.Label(self.db_results_frame, text=f"⚠️ {result['error']}",
                     font=('Courier', 9), bg='#161b22', fg='#d29922',
                     wraplength=480, justify='left').pack(anchor='w')
            return

        if not result.get('results'):
            tk.Label(self.db_results_frame,
                     text="No close matches found in UniProt. Sequence may be too short or synthetic.\n"
                          "Try searching manually at https://blast.ncbi.nlm.nih.gov",
                     font=('Courier', 9), bg='#161b22', fg='#6e7681',
                     wraplength=480, justify='left').pack(anchor='w')
            return

        for r in result['results']:
            box = tk.Frame(self.db_results_frame, bg='#0d1117',
                           highlightbackground='#30363d', highlightthickness=1)
            box.pack(fill='x', pady=4, ipadx=8, ipady=6)
            tk.Label(box, text=r['name'], font=('Courier', 10, 'bold'),
                     bg='#0d1117', fg='#d2a8ff').pack(anchor='w', padx=8, pady=(6,0))
            tk.Label(box, text=f"Organism: {r['organism']}    Accession: {r['accession']}",
                     font=('Courier', 8), bg='#0d1117', fg='#8b949e').pack(anchor='w', padx=8)
            tk.Label(box, text=r['function'], font=('Courier', 9),
                     bg='#0d1117', fg='#c9d1d9', wraplength=460, justify='left'
                     ).pack(anchor='w', padx=8, pady=4)
            if r['url']:
                link = tk.Label(box, text=f"→ {r['url']}", font=('Courier', 8),
                                bg='#0d1117', fg='#58a6ff', cursor='hand2')
                link.pack(anchor='w', padx=8, pady=(0,6))
                link.bind('<Button-1>', lambda e, url=r['url']: os.startfile(url)
                          if os.name=='nt' else os.system(f"xdg-open '{url}'"))

    # ──────────────────────────────────────────────────────────
    # HISTORY WINDOW
    # ──────────────────────────────────────────────────────────
    def _open_history(self):
        win = tk.Toplevel(self.root)
        win.title("Analysis History")
        win.geometry("1000x500")
        win.configure(bg='#0d1117')

        cols = ('ID', 'Username', 'Type', 'Input Seq (truncated)', 'Protein Seq', 'Timestamp')
        tree = ttk.Treeview(win, columns=cols, show='headings', height=18)

        widths = [40, 120, 60, 250, 150, 170]
        for col, w in zip(cols, widths):
            tree.heading(col, text=col)
            tree.column(col, width=w)

        records = get_all_records()
        for rec in records:
            id_, username, inp, stype, mrna, aas, prot, ts = rec
            tree.insert('', 'end', values=(
                id_, username, stype,
                inp[:40] + '...' if len(inp) > 40 else inp,
                prot[:20] + '...' if len(prot) > 20 else prot,
                ts
            ))

        tree.pack(fill='both', expand=True, padx=10, pady=10)

        def delete_selected():
            selected = tree.selection()
            if not selected:
                messagebox.showwarning("No selection", "Select a record to delete.")
                return
            rid = tree.item(selected[0])['values'][0]
            if messagebox.askyesno("Confirm", f"Delete record ID {rid}?"):
                delete_record(rid)
                tree.delete(selected[0])

        tk.Button(win, text="🗑️ Delete Selected", command=delete_selected,
                  bg='#da3633', fg='white', font=('Courier', 10),
                  relief='flat', cursor='hand2', padx=10
                  ).pack(pady=(0, 10))


def main():
    root = tk.Tk()
    app = DNAAnalyzerGUI(root)
    root.mainloop()


if __name__ == '__main__':
    main()