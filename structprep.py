# -*- coding: utf-8 -*-
"""
StructPrep - Desktop Application
Metalloprotein and Redox Protein Research Tool
Works on Windows and Linux with Python 2.7+ and Python 3.x
No extra packages needed.
Run: python structprep.py
"""

import sys
import os
from datetime import datetime

# Support both Python 2 and Python 3
if sys.version_info[0] >= 3:
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox, scrolledtext
else:
    import Tkinter as tk
    import ttk
    import tkFileDialog as filedialog
    import tkMessageBox as messagebox
    import ScrolledText as scrolledtext

import extras


def resource(name):
    base = getattr(sys, '_MEIPASS', os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(base, name)


# --- Residue Classification ---

METALS = set([
    'CU','FE','ZN','MG','MN','CA','CO','NI','MO','SE','NA','K','CL',
    'FE2','FE3','CU1','CU2','ZN1','ZN2','HG','CD','PB','AU','AG','PT',
    'PD','RU','RH','MN2','MN3','CO2','CO3','NI2','V','CR','W','CS',
    'RB','BA','SR','LI','BE','SF4','FES','FEO','F3S','NFS','CFM','NCO','CUZ',
    'MO3','MO5','MO6','VMO','VOO','OXO','FS4','FX4',
])

WATER = set(['HOH','WAT','H2O','DOD','D2O','SOL','TIP','SPC'])

AA = set([
    'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU',
    'LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL','MSE','HYP',
    'PCA','SEC','PYL','HIE','HID','HIP','CYX','ASH','GLH','LYN',
    'ACE','NME','NH2',
    'CSO','CSD','OCS','CME','SEP','TPO','PTR','KCX','LLP','TPQ','MLY','SME',
])

# Cofactors and clusters that quick select never marks (click to remove)
COFACTORS = set([
    'HEM','HEC','HEA','HEB','HAS','SRM','CLA','BCL','F43','B12','CNC',
    'FAD','FMN','NAD','NAI','NAP','NDP','PQQ','TPQ','MGD','MTE','PCD',
    'SF4','FES','F3S','FS4','CLF','ICS','HCA','OEX','OEC','CUA','CUZ',
    'FEO','H4B','COA','PLP','TPP',
])

METAL_ELEMENTS = set(['CU','FE','ZN','MG','MN','CA','CO','NI','MO','W','V'])


def is_hydrogen(line):
    element = line[76:78].strip().upper()
    if element:
        return element in ('H', 'D')
    # No element column: fall back to the atom name
    if line[17:20].strip().upper() in METALS:
        return False
    name = line[12:16].upper()
    if name[0] in ' 0123456789':
        return name[1:2] in ('H', 'D')
    return name[0] == 'H' and (line[:4] == 'ATOM' or len(name.strip()) == 4)


def xyz(line):
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


def bound_waters(lines, cutoff=3.0):
    """Serial numbers of waters within cutoff (A) of a metal atom."""
    metals = [xyz(l) for l in lines
              if l[:6].strip() in ('ATOM', 'HETATM')
              and l[76:78].strip().upper() in METAL_ELEMENTS]
    keys = set()
    for l in lines:
        if (l[:6].strip() in ('ATOM', 'HETATM')
                and l[17:20].strip().upper() in WATER
                and not is_hydrogen(l)):
            p = xyz(l)
            if any(sum((a - b) ** 2 for a, b in zip(p, m)) <= cutoff ** 2
                   for m in metals):
                keys.add(l[17:27])
    return keys


TYPE_COLORS = {
    'aa':     '#2d9e6b',
    'metal':  '#c47f17',
    'water':  '#2980b9',
    'ligand': '#9b2c6f',
    'other':  '#6c7a89',
}

TYPE_LABELS = {
    'aa':     'Amino Acid',
    'metal':  'Metal Ion',
    'water':  'Water',
    'ligand': 'Ligand',
    'other':  'Other',
}

# --- Theme Colors ---
BG       = '#0f1117'
SURFACE  = '#1a1d27'
SURFACE2 = '#22263a'
BORDER   = '#2e3350'
TEXT     = '#e8eaf6'
TEXT2    = '#8b90b8'
TEXT3    = '#555a80'
ACCENT   = '#5c7cfa'
RED      = '#f87171'
RED_DIM  = '#3d1010'
GREEN    = '#40c97b'


def classify(res_name, record_type):
    r = res_name.strip().upper()
    if r in AA:
        return 'aa'
    if r in METALS:
        return 'metal'
    if r in WATER:
        return 'water'
    if record_type == 'HETATM':
        return 'ligand'
    return 'other'


def extras_metals():
    return METAL_ELEMENTS


# --- Main Application ---

class StructPrep(tk.Tk):
    def __init__(self):
        tk.Tk.__init__(self)
        self.title('StructPrep - Protein Structure Preparation Tool')
        self.geometry('1200x780')
        self.minsize(900, 600)
        self.configure(bg=BG)

        try:
            self.icon = tk.PhotoImage(file=resource('structprep.png'))
            self.iconphoto(True, self.icon)
        except Exception:
            pass

        self.pdb_lines   = []
        self.residue_map = {}
        self.selected    = set()
        self.file_path   = ''
        self.chip_frames = {}
        self.bound       = set()
        self.fetched_from = ''
        self.remove_h    = tk.BooleanVar(self, value=False)
        self.keep_bound  = tk.BooleanVar(self, value=True)

        self._build_ui()
        self._set_empty_state()

    def _build_ui(self):
        self._style()

        # Top bar
        topbar = tk.Frame(self, bg=SURFACE, height=54)
        topbar.pack(fill='x', side='top')
        topbar.pack_propagate(False)

        logo = tk.Label(topbar, text='SP', bg=ACCENT, fg='white',
                        font=('Segoe UI', 11, 'bold'), width=4, relief='flat')
        logo.pack(side='left', padx=(14, 8), pady=10, ipady=2)

        tk.Label(topbar, text='StructPrep', bg=SURFACE, fg=TEXT,
                 font=('Segoe UI', 13, 'bold')).pack(side='left')
        tk.Label(topbar, text=' - Protein Structure Preparation Tool',
                 bg=SURFACE, fg=TEXT2, font=('Segoe UI', 10)).pack(side='left')
        tk.Label(topbar, text='Metalloprotein and Redox Protein Ready',
                 bg=SURFACE2, fg=ACCENT, font=('Segoe UI', 9),
                 padx=10, pady=3).pack(side='right', padx=14)

        # Main area
        main = tk.Frame(self, bg=BG)
        main.pack(fill='both', expand=True)

        self.left = tk.Frame(main, bg=SURFACE, width=270)
        self.left.pack(side='left', fill='y')
        self.left.pack_propagate(False)

        self.right = tk.Frame(main, bg=BG)
        self.right.pack(side='left', fill='both', expand=True)

        self._build_left()
        self._build_right()

    def _style(self):
        s = ttk.Style(self)
        s.theme_use('clam')
        s.configure('TScrollbar', background=SURFACE2, troughcolor=SURFACE,
                    arrowcolor=TEXT2, bordercolor=BORDER, relief='flat')
        s.configure('Vertical.TScrollbar', width=8)

    def _build_left(self):
        p = self.left

        # Open file button
        up_frame = tk.Frame(p, bg=SURFACE, pady=14, padx=14)
        up_frame.pack(fill='x')

        self.source = tk.StringVar(self, value='RCSB PDB')
        menu = tk.OptionMenu(up_frame, self.source, 'RCSB PDB', 'PDBe',
                             'AlphaFold (UniProt ID)')
        menu.config(bg=SURFACE2, fg=TEXT, relief='flat', highlightthickness=0)
        menu.pack(fill='x')
        row = tk.Frame(up_frame, bg=SURFACE)
        row.pack(fill='x', pady=(3, 6))
        self.code = tk.Entry(row, width=12, font=('Segoe UI', 11))
        self.code.pack(side='left', fill='x', expand=True)
        self.code.bind('<Return>', lambda e: self.fetch_structure())
        tk.Button(row, text='Fetch', bg=ACCENT, fg='white', relief='flat',
                  command=self.fetch_structure).pack(side='left', padx=(4, 0))

        tk.Button(
            up_frame, text='Open PDB / mmCIF File',
            bg=ACCENT, fg='white', activebackground='#4a6cf7',
            font=('Segoe UI', 11, 'bold'),
            relief='flat', bd=0, padx=12, pady=10, cursor='hand2',
            command=self.open_file
        ).pack(fill='x')

        tk.Label(up_frame, text='Supports .pdb, .ent and .cif',
                 bg=SURFACE, fg=TEXT3, font=('Segoe UI', 9)).pack(pady=(4, 0))

        self._hsep(p)

        # File info
        self.info_frame = tk.Frame(p, bg=SURFACE, padx=14)
        self.info_frame.pack(fill='x', pady=(8, 0))
        self.lbl_filename = tk.Label(self.info_frame, text='', bg=SURFACE, fg=GREEN,
                                     font=('Segoe UI', 9, 'bold'),
                                     wraplength=220, justify='left')
        self.lbl_filename.pack(anchor='w')
        self.lbl_filemeta = tk.Label(self.info_frame, text='', bg=SURFACE, fg=TEXT2,
                                     font=('Segoe UI', 9))
        self.lbl_filemeta.pack(anchor='w')

        # Stats
        self.stats_frame = tk.Frame(p, bg=SURFACE, padx=12)
        self.stats_frame.pack(fill='x', pady=10)

        self.stat_vars = {}
        stats = [
            ('Total atom lines', 'total'),
            ('Unique residues',  'unique'),
            ('Selected types',   'sel'),
            ('Lines to remove',  'remove'),
        ]
        for i, (label, key) in enumerate(stats):
            row, col = divmod(i, 2)
            card = tk.Frame(self.stats_frame, bg=SURFACE2, padx=8, pady=6)
            card.grid(row=row, column=col, padx=3, pady=3, sticky='nsew')
            self.stats_frame.columnconfigure(col, weight=1)
            tk.Label(card, text=label, bg=SURFACE2, fg=TEXT3,
                     font=('Segoe UI', 8)).pack(anchor='w')
            v = tk.StringVar(value='--')
            self.stat_vars[key] = v
            color = RED if key in ('sel', 'remove') else TEXT
            tk.Label(card, textvariable=v, bg=SURFACE2, fg=color,
                     font=('Segoe UI', 14, 'bold')).pack(anchor='w')

        self._hsep(p)

        # Quick select
        qs = tk.Frame(p, bg=SURFACE, padx=12)
        qs.pack(fill='x', pady=(6, 0))
        tk.Label(qs, text='QUICK SELECT', bg=SURFACE, fg=TEXT3,
                 font=('Segoe UI', 8, 'bold')).pack(anchor='w', pady=(0, 6))

        buttons = [
            ('All Metal Ions  (Cu, Fe, Zn, Mo...)', lambda: self.quick_select('metal')),
            ('Water           (HOH, WAT)',           lambda: self.quick_select('water')),
            ('Ligands         (Small molecules)',    lambda: self.quick_select('ligand')),
            ('All HETATM      (Metals+Water+Lig)',   lambda: self.quick_select('all-hetatm')),
            ('Clear Selection',                      lambda: self.quick_select('none')),
        ]
        for label, cmd in buttons:
            tk.Button(qs, text=label, bg=SURFACE2, fg=TEXT2,
                      activebackground=BORDER, activeforeground=TEXT,
                      font=('Segoe UI', 9), relief='flat', bd=0,
                      padx=8, pady=5, cursor='hand2', anchor='w',
                      command=cmd).pack(fill='x', pady=2)

        self._hsep(p)

        for text, var in (('Remove hydrogens (H, D)', self.remove_h),
                          ('Keep metal-bound waters', self.keep_bound)):
            tk.Checkbutton(qs, text=text, variable=var, bg=SURFACE, fg=TEXT,
                           selectcolor=SURFACE2, activebackground=SURFACE,
                           activeforeground=TEXT, font=('Segoe UI', 9),
                           command=self._options_changed).pack(anchor='w')

        # Legend
        leg = tk.Frame(p, bg=SURFACE, padx=12)
        leg.pack(fill='x', pady=(6, 0))
        tk.Label(leg, text='LEGEND', bg=SURFACE, fg=TEXT3,
                 font=('Segoe UI', 8, 'bold')).pack(anchor='w', pady=(0, 4))
        for typ, color in TYPE_COLORS.items():
            row = tk.Frame(leg, bg=SURFACE)
            row.pack(anchor='w', pady=1)
            dot = tk.Canvas(row, width=10, height=10, bg=SURFACE,
                            highlightthickness=0)
            dot.pack(side='left')
            dot.create_oval(1, 1, 9, 9, fill=color, outline='')
            tk.Label(row, text=TYPE_LABELS[typ], bg=SURFACE, fg=TEXT2,
                     font=('Segoe UI', 9)).pack(side='left', padx=4)

        self._hsep(p)

        # Action buttons
        act = tk.Frame(p, bg=SURFACE, padx=12, pady=10)
        act.pack(fill='x', side='bottom')

        self.btn_download = tk.Button(
            act, text='Download Cleaned PDB',
            bg=ACCENT, fg='white', activebackground='#4a6cf7',
            font=('Segoe UI', 10, 'bold'), relief='flat', bd=0,
            padx=10, pady=8, cursor='hand2', state='disabled',
            command=self.download_cleaned
        )
        self.btn_download.pack(fill='x', pady=(0, 4))

        self.btn_report = tk.Button(
            act, text='View Cleaning Report',
            bg=SURFACE2, fg=TEXT2, activebackground=BORDER,
            font=('Segoe UI', 10), relief='flat', bd=0,
            padx=10, pady=7, cursor='hand2', state='disabled',
            command=self.show_report
        )
        self.btn_report.pack(fill='x', pady=(0, 4))

        self.btn_reset = tk.Button(
            act, text='Reset / Load New File',
            bg=SURFACE2, fg=RED, activebackground=RED_DIM,
            font=('Segoe UI', 10), relief='flat', bd=0,
            padx=10, pady=7, cursor='hand2', state='disabled',
            command=self.reset_all
        )
        self.btn_reset.pack(fill='x')

    def _build_right(self):
        self.lbl_info = tk.Label(self.right, text='', bg=SURFACE, fg=TEXT,
                                 font=('Segoe UI', 9), justify='left',
                                 anchor='w', padx=12, pady=8)
        self.lbl_info.pack(fill='x', padx=10, pady=(10, 0))
        self.lbl_info.bind('<Configure>', lambda e: self.lbl_info.config(
            wraplength=max(e.width - 30, 200)))
        self.notebook = ttk.Notebook(self.right)
        self.notebook.pack(fill='both', expand=True, padx=10, pady=10)

        self.tab_residues = tk.Frame(self.notebook, bg=BG)
        self.notebook.add(self.tab_residues, text='  Residue Selector  ')

        tab = tk.Frame(self.notebook, bg=BG)
        self.notebook.add(tab, text='  3D View  ')
        bar = tk.Frame(tab, bg=BG)
        bar.pack(fill='x')
        tk.Label(bar, text='Drag to rotate, scroll to zoom. Removed atoms are hidden.',
                 bg=BG, fg=TEXT2).pack(side='left', padx=8)
        self.viewer = extras.Viewer(tab, extras_metals())
        tk.Button(bar, text='Reset view', command=self.viewer.reset).pack(side='right', padx=8, pady=4)
        self.viewer.pack(fill='both', expand=True)

        self.tab_preview = tk.Frame(self.notebook, bg=BG)
        self.notebook.add(self.tab_preview, text='  File Preview  ')

        self._build_residue_tab()
        self._build_preview_tab()

    def _build_residue_tab(self):
        p = self.tab_residues

        hdr = tk.Frame(p, bg=BG)
        hdr.pack(fill='x', padx=12, pady=(12, 6))
        self.lbl_grid_title = tk.Label(hdr, text='All Residues Found in File',
                                       bg=BG, fg=TEXT,
                                       font=('Segoe UI', 12, 'bold'))
        self.lbl_grid_title.pack(side='left')
        self.lbl_sel_count = tk.Label(hdr, text='', bg=BG, fg=RED,
                                      font=('Segoe UI', 10))
        self.lbl_sel_count.pack(side='left', padx=12)

        tk.Label(p, text='Click a residue chip to mark it for removal. Red = will be removed.',
                 bg=BG, fg=TEXT3, font=('Segoe UI', 9)).pack(anchor='w', padx=12)

        outer = tk.Frame(p, bg=BG)
        outer.pack(fill='both', expand=True, padx=8, pady=8)

        canvas = tk.Canvas(outer, bg=BG, highlightthickness=0)
        vsb = ttk.Scrollbar(outer, orient='vertical', command=canvas.yview)
        canvas.configure(yscrollcommand=vsb.set)
        vsb.pack(side='right', fill='y')
        canvas.pack(side='left', fill='both', expand=True)

        self.grid_inner = tk.Frame(canvas, bg=BG)
        self.grid_window = canvas.create_window((0, 0), window=self.grid_inner,
                                                anchor='nw')

        self.grid_inner.bind('<Configure>',
            lambda e: canvas.configure(scrollregion=canvas.bbox('all')))
        canvas.bind('<Configure>',
            lambda e: canvas.itemconfig(self.grid_window, width=e.width))
        canvas.bind_all('<MouseWheel>',
            lambda e: canvas.yview_scroll(int(-1 * (e.delta / 120)), 'units'))
        canvas.bind_all('<Button-4>',
            lambda e: canvas.yview_scroll(-1, 'units'))
        canvas.bind_all('<Button-5>',
            lambda e: canvas.yview_scroll(1, 'units'))
        self.grid_canvas = canvas

        self.empty_label = tk.Label(
            self.grid_inner,
            text='Load a PDB file to see residues here.',
            bg=BG, fg=TEXT3, font=('Segoe UI', 12), pady=60
        )
        self.empty_label.grid(row=0, column=0, padx=20)

    def _build_preview_tab(self):
        p = self.tab_preview

        hdr = tk.Frame(p, bg=BG)
        hdr.pack(fill='x', padx=12, pady=(12, 4))
        tk.Label(hdr, text='File Preview',
                 bg=BG, fg=TEXT, font=('Segoe UI', 12, 'bold')).pack(side='left')
        tk.Label(hdr, text='  Red = lines to be removed  |  White = kept',
                 bg=BG, fg=TEXT2, font=('Segoe UI', 9)).pack(side='left')

        self.preview_text = scrolledtext.ScrolledText(
            p, bg=SURFACE, fg=TEXT2,
            font=('Courier New', 9), wrap='none',
            insertbackground=TEXT, selectbackground=ACCENT,
            relief='flat', bd=0, padx=10, pady=10,
            state='disabled'
        )
        self.preview_text.pack(fill='both', expand=True, padx=8, pady=8)
        self.preview_text.tag_configure('kept',    foreground=TEXT)
        self.preview_text.tag_configure('removed', foreground=RED,
                                        overstrike=True)
        self.preview_text.tag_configure('other',   foreground=TEXT3)

    # --- Helpers ---

    def _hsep(self, parent):
        tk.Frame(parent, bg=BORDER, height=1).pack(fill='x', pady=4)

    def _set_empty_state(self):
        self.lbl_filename.config(text='No file loaded')
        self.lbl_filemeta.config(text='')
        for key in self.stat_vars:
            self.stat_vars[key].set('--')
        self.lbl_sel_count.config(text='')
        self.btn_download.config(state='disabled')
        self.btn_report.config(state='disabled')
        self.btn_reset.config(state='disabled')

    # --- File Loading ---

    def open_file(self):
        path = filedialog.askopenfilename(
            title='Select PDB File',
            filetypes=[('Structures', '*.pdb *.ent *.cif'), ('All Files', '*.*')]
        )
        if path:
            self.load_path(path)

    def fetch_structure(self):
        self.config(cursor='watch')
        self.update_idletasks()
        try:
            path = extras.fetch(self.source.get(), self.code.get(),
                                os.path.join(os.path.expanduser('~'), 'StructPrep_downloads'))
        except Exception as e:
            messagebox.showerror('Download failed', str(e))
            return
        finally:
            self.config(cursor='')
        self.fetched_from = self.source.get().split(' (')[0]
        self.load_path(path)

    def load_path(self, path):
        try:
            with open(path, 'r') as f:
                text = f.read()
            is_cif = path.lower().endswith('.cif')
            info = extras.protein_info(text, is_cif)
            if is_cif:
                text = extras.cif_to_pdb(text)
        except Exception as e:
            messagebox.showerror('Error', 'Could not read file:\n' + str(e))
            return
        self.file_path = path
        name = os.path.basename(path)
        if self.fetched_from:
            name += '  (downloaded from ' + self.fetched_from + ')'
        self.lbl_info.config(text='File: ' + name + '\n' +
                             (info or 'No protein details in this file.'))
        self.fetched_from = ''
        self._parse(text)
        self._populate_ui()

    def _parse(self, text):
        self.residue_map = {}
        self.selected    = set()
        self.pdb_lines   = text.splitlines()

        for line in self.pdb_lines:
            rec = line[:6].strip()
            if rec not in ('ATOM', 'HETATM'):
                continue
            res_name = line[17:20].strip().upper()
            chain_id = line[21:22].strip() or '?'

            if res_name not in self.residue_map:
                self.residue_map[res_name] = {
                    'name':   res_name,
                    'count':  0,
                    'type':   classify(res_name, rec),
                    'chains': set(),
                }
            self.residue_map[res_name]['count']  += 1
            self.residue_map[res_name]['chains'].add(chain_id)

    def _populate_ui(self):
        name    = os.path.basename(self.file_path)
        size_kb = os.path.getsize(self.file_path) / 1024.0
        atom_lines = [l for l in self.pdb_lines
                      if l[:6].strip() in ('ATOM', 'HETATM')]

        self.lbl_filename.config(text=name)
        self.lbl_filemeta.config(
            text=str(round(size_kb, 1)) + ' KB  |  ' +
                 str(len(self.pdb_lines)) + ' lines total'
        )
        self.stat_vars['total'].set(str(len(atom_lines)))
        self.stat_vars['unique'].set(str(len(self.residue_map)))
        self.stat_vars['sel'].set('0')
        self.stat_vars['remove'].set('0')

        self.btn_download.config(state='disabled')
        self.btn_report.config(state='normal')
        self.btn_reset.config(state='normal')

        self.bound = bound_waters(self.pdb_lines)
        self.viewer.hidden = set()
        self.viewer.reset()
        self.viewer.load(self.pdb_lines, WATER)
        self._render_grid()
        self._update_stats()
        self._render_preview()

    # --- Grid ---

    def _render_grid(self):
        for w in self.grid_inner.winfo_children():
            w.destroy()
        self.chip_frames = {}

        sorted_res = sorted(
            self.residue_map.values(),
            key=lambda r: (
                {'aa': 0, 'metal': 1, 'ligand': 2, 'water': 3, 'other': 4}[r['type']],
                -r['count']
            )
        )

        cols = 4
        for i, res in enumerate(sorted_res):
            row, col = divmod(i, cols)
            name  = res['name']
            typ   = res['type']
            color = TYPE_COLORS[typ]

            frame = tk.Frame(self.grid_inner, bg=SURFACE,
                             padx=0, pady=0, cursor='hand2')
            frame.grid(row=row, column=col, padx=5, pady=5, sticky='nsew')
            self.grid_inner.columnconfigure(col, weight=1)

            inner = tk.Frame(frame, bg=SURFACE, padx=9, pady=7)
            inner.pack(fill='both', expand=True)

            top_row = tk.Frame(inner, bg=SURFACE)
            top_row.pack(fill='x')

            dot_c = tk.Canvas(top_row, width=10, height=10, bg=SURFACE,
                              highlightthickness=0)
            dot_c.pack(side='left')
            dot_c.create_oval(1, 1, 9, 9, fill=color, outline='')

            tk.Label(top_row, text=name, bg=SURFACE, fg=TEXT,
                     font=('Courier New', 11, 'bold')).pack(side='left', padx=4)
            tk.Label(top_row, text=str(res['count']), bg=SURFACE, fg=TEXT3,
                     font=('Segoe UI', 9)).pack(side='right')

            bot_row = tk.Frame(inner, bg=SURFACE)
            bot_row.pack(fill='x', pady=(2, 0))
            tk.Label(bot_row, text=TYPE_LABELS[typ], bg=SURFACE, fg=color,
                     font=('Segoe UI', 8)).pack(side='left')
            chains_str = ','.join(sorted(res['chains']))[:18]
            tk.Label(bot_row, text='Chain: ' + chains_str, bg=SURFACE, fg=TEXT3,
                     font=('Segoe UI', 7)).pack(side='right')

            self.chip_frames[name] = frame
            for widget in self._all_children(frame):
                widget.bind('<Button-1>', lambda e, n=name: self._toggle(n))
            frame.bind('<Button-1>', lambda e, n=name: self._toggle(n))

    def _all_children(self, widget):
        children = widget.winfo_children()
        result   = list(children)
        for child in children:
            result += self._all_children(child)
        return result

    # --- Toggle ---

    def _toggle(self, name):
        if name in self.selected:
            self.selected.discard(name)
        else:
            self.selected.add(name)
        self._refresh_chip(name)
        self._update_stats()
        self._render_preview()

    def _refresh_chip(self, name):
        frame = self.chip_frames.get(name)
        if not frame:
            return
        selected = name in self.selected
        bg_color = RED_DIM if selected else SURFACE
        self._recolor(frame, bg_color, selected)

    def _recolor(self, widget, bg, selected):
        try:
            widget.configure(bg=bg)
        except Exception:
            pass
        for child in widget.winfo_children():
            try:
                cls = child.winfo_class()
                if cls in ('Label', 'Frame', 'Canvas'):
                    child.configure(bg=bg)
                if cls == 'Label' and selected:
                    cur = child.cget('fg')
                    if cur == TEXT:
                        child.configure(fg=RED)
                elif cls == 'Label' and not selected:
                    cur = child.cget('fg')
                    if cur == RED:
                        child.configure(fg=TEXT)
            except Exception:
                pass
            self._recolor(child, bg, selected)

    def quick_select(self, mode):
        self.selected.clear()
        if mode != 'none':
            for res in self.residue_map.values():
                if res['name'] in COFACTORS:
                    continue
                if mode == 'metal'       and res['type'] == 'metal':
                    self.selected.add(res['name'])
                elif mode == 'water'     and res['type'] == 'water':
                    self.selected.add(res['name'])
                elif mode == 'ligand'    and res['type'] == 'ligand':
                    self.selected.add(res['name'])
                elif mode == 'all-hetatm' and res['type'] in ('metal','water','ligand'):
                    self.selected.add(res['name'])

        for name in self.residue_map:
            self._refresh_chip(name)
        self._update_stats()
        self._render_preview()

    def _is_removed(self, line):
        rec = line[:6].strip()
        if rec not in ('ATOM', 'HETATM', 'ANISOU'):
            return False
        if self.remove_h.get() and is_hydrogen(line):
            return True
        res = line[17:20].strip().upper()
        if res not in self.selected:
            return False
        if res in WATER and self.keep_bound.get() and line[17:27] in self.bound:
            return False
        return True

    def _options_changed(self):
        if self.pdb_lines:
            self._update_stats()
            self._render_preview()

    def _update_stats(self):
        removed = sum(
            1 for l in self.pdb_lines
            if l[:6].strip() in ('ATOM', 'HETATM') and self._is_removed(l)
        )
        self.stat_vars['sel'].set(str(len(self.selected)))
        self.stat_vars['remove'].set(str(removed))
        if self.selected:
            self.lbl_sel_count.config(
                text=str(len(self.selected)) + ' residue type(s) marked for removal'
            )
        else:
            self.lbl_sel_count.config(text='')
        self.btn_download.config(state='normal' if removed else 'disabled')

    # --- Preview ---

    def _render_preview(self):
        # hide in 3D every residue whose heavy atoms are removed
        self.viewer.draw(set(l[17:27] for l in self.pdb_lines
                             if l[:6].strip() in ('ATOM', 'HETATM')
                             and not is_hydrogen(l) and self._is_removed(l)))
        pt = self.preview_text
        pt.config(state='normal')
        pt.delete('1.0', 'end')

        atom_lines = [
            (i, l) for i, l in enumerate(self.pdb_lines)
            if l[:6].strip() in ('ATOM', 'HETATM')
        ]
        shown = atom_lines[:200]

        for _, line in shown:
            if self._is_removed(line):
                pt.insert('end', line + '\n', 'removed')
            else:
                pt.insert('end', line + '\n', 'kept')

        if len(atom_lines) > 200:
            pt.insert('end',
                '\n... and ' + str(len(atom_lines) - 200) +
                ' more atom lines not shown ...\n', 'other')

        pt.config(state='disabled')

    # --- Download ---

    def download_cleaned(self):
        base      = os.path.splitext(os.path.basename(self.file_path))[0]
        save_path = filedialog.asksaveasfilename(
            title='Save Cleaned PDB',
            defaultextension='.pdb',
            initialfile=base + '_cleaned.pdb',
            filetypes=[('PDB Files', '*.pdb'), ('All Files', '*.*')]
        )
        if not save_path:
            return

        gone = set(l[6:11].strip() for l in self.pdb_lines
                   if l[:6].strip() in ('ATOM', 'HETATM')
                   and self._is_removed(l))
        kept = []
        for l in self.pdb_lines:
            if self._is_removed(l):
                continue
            if l.startswith('CONECT'):
                ids = [l[i:i + 5].strip() for i in (6, 11, 16, 21, 26)]
                ids = [x for x in ids if x]
                if not ids or ids[0] in gone:
                    continue
                partners = [x for x in ids[1:] if x not in gone]
                if not partners:
                    continue
                l = 'CONECT' + ''.join(x.rjust(5) for x in ids[:1] + partners)
            kept.append(l)
        try:
            with open(save_path, 'w') as f:
                f.write('\n'.join(kept))
            removed_count = len(self.pdb_lines) - len(kept)
            messagebox.showinfo(
                'File Saved',
                'Cleaned PDB saved successfully!\n\n' +
                'File: ' + os.path.basename(save_path) + '\n' +
                'Lines removed: ' + str(removed_count) + '\n' +
                'Lines kept:    ' + str(len(kept))
            )
        except Exception as e:
            messagebox.showerror('Save Error', 'Could not save file:\n' + str(e))

    # --- Report ---

    def show_report(self):
        win = tk.Toplevel(self)
        win.title('StructPrep - Cleaning Report')
        win.geometry('640x520')
        win.configure(bg=BG)

        tk.Label(win, text='Cleaning Report', bg=BG, fg=TEXT,
                 font=('Segoe UI', 13, 'bold')).pack(anchor='w', padx=16, pady=(14, 6))

        txt = scrolledtext.ScrolledText(
            win, bg=SURFACE, fg=TEXT2,
            font=('Courier New', 9), relief='flat',
            bd=0, padx=12, pady=12
        )
        txt.pack(fill='both', expand=True, padx=12, pady=(0, 8))
        txt.insert('end', self._build_report())
        txt.config(state='disabled')

        btn_row = tk.Frame(win, bg=BG)
        btn_row.pack(fill='x', padx=12, pady=(0, 12))

        def copy_report():
            win.clipboard_clear()
            win.clipboard_append(self._build_report())
            messagebox.showinfo('Copied', 'Report copied to clipboard!')

        def save_report():
            path = filedialog.asksaveasfilename(
                title='Save Report',
                defaultextension='.txt',
                initialfile='structprep_report.txt',
                filetypes=[('Text Files', '*.txt'), ('All Files', '*.*')]
            )
            if path:
                with open(path, 'w') as f:
                    f.write(self._build_report())
                messagebox.showinfo('Saved', 'Report saved to:\n' + path)

        tk.Button(btn_row, text='Copy to Clipboard', bg=ACCENT, fg='white',
                  font=('Segoe UI', 10), relief='flat', bd=0,
                  padx=14, pady=7, cursor='hand2',
                  command=copy_report).pack(side='left', padx=(0, 8))
        tk.Button(btn_row, text='Save as .txt', bg=SURFACE2, fg=TEXT2,
                  font=('Segoe UI', 10), relief='flat', bd=0,
                  padx=14, pady=7, cursor='hand2',
                  command=save_report).pack(side='left')
        tk.Button(btn_row, text='Close', bg=SURFACE2, fg=TEXT2,
                  font=('Segoe UI', 10), relief='flat', bd=0,
                  padx=14, pady=7, cursor='hand2',
                  command=win.destroy).pack(side='right')

    def _build_report(self):
        lines = []
        now   = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
        atom_lines = [l for l in self.pdb_lines
                      if l[:6].strip() in ('ATOM', 'HETATM')]
        removed_count = sum(1 for l in atom_lines if self._is_removed(l))

        lines += [
            'STRUCTPREP CLEANING REPORT',
            '=' * 60,
            'File      : ' + os.path.basename(self.file_path),
            'Path      : ' + self.file_path,
            'Generated : ' + now,
            '',
            'SUMMARY',
            '-' * 40,
            'Total atom/HETATM lines  : ' + str(len(atom_lines)),
            'Lines removed            : ' + str(removed_count),
            'Lines kept               : ' + str(len(atom_lines) - removed_count),
            'Residue types removed    : ' + str(len(self.selected)),
            'Hydrogens removed        : ' + ('yes' if self.remove_h.get() else 'no'),
            'Metal-bound waters kept  : ' + (str(len(self.bound))
                                             if self.keep_bound.get() else 'no'),
            '',
            'RESIDUE TYPE DETAILS',
            '-' * 40,
            '{:<8} {:<12} {:>8}  {:<12} {}'.format(
                'Name', 'Status', 'Atoms', 'Type', 'Chains'),
            '-' * 60,
        ]
        sorted_res = sorted(
            self.residue_map.values(),
            key=lambda r: (
                {'aa': 0, 'metal': 1, 'ligand': 2, 'water': 3, 'other': 4}[r['type']],
                -r['count']
            )
        )
        for r in sorted_res:
            status = '[REMOVED]' if r['name'] in self.selected else '[KEPT   ]'
            chains = ','.join(sorted(r['chains']))
            lines.append('{:<8} {:<12} {:>8}  {:<12} {}'.format(
                r['name'], status, r['count'], r['type'], chains
            ))
        return '\n'.join(lines)

    # --- Reset ---

    def reset_all(self):
        if not messagebox.askyesno('Reset', 'Clear current file and start fresh?'):
            return
        self.pdb_lines   = []
        self.residue_map = {}
        self.selected    = set()
        self.file_path   = ''
        self.chip_frames = {}

        for w in self.grid_inner.winfo_children():
            w.destroy()
        self.empty_label = tk.Label(
            self.grid_inner,
            text='Load a PDB file to see residues here.',
            bg=BG, fg=TEXT3, font=('Segoe UI', 12), pady=60
        )
        self.empty_label.grid(row=0, column=0, padx=20)

        self.preview_text.config(state='normal')
        self.preview_text.delete('1.0', 'end')
        self.preview_text.config(state='disabled')
        self.viewer.points = []
        self.viewer.draw()
        self.lbl_info.config(text='')

        self._set_empty_state()


# --- Entry Point ---

if __name__ == '__main__':
    app = StructPrep()
    app.mainloop()
