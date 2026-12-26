"""3D viewer, structure download and mmCIF reading for StructPrep."""
import json, math, os, re
try:
    from urllib.request import urlopen
except ImportError:
    from urllib2 import urlopen
try:
    import tkinter as tk
except ImportError:
    import Tkinter as tk


def cif_to_pdb(text):
    cols, out, first = [], [], None
    for line in text.splitlines():
        if line.startswith('_atom_site.'):
            cols.append(line.split('.', 1)[1].strip())
            continue
        if not cols:
            continue
        if line.startswith(('#', 'loop_', '_')):
            break
        v = [a or b or c for a, b, c in re.findall(
            r"""'(.*?)'(?=\s|$)|"(.*?)"(?=\s|$)|(\S+)""", line)]
        if len(v) != len(cols):
            raise ValueError('Unsupported mmCIF atom table layout')
        d = dict(zip(cols, v))
        first = first or d.get('pdbx_PDB_model_num')
        if d.get('pdbx_PDB_model_num') != first:
            continue
        def get(k):
            x = d.get('auth_' + k, d.get('label_' + k, ''))
            return '' if x in ('.', '?') else x
        name, res, chain = get('atom_id'), get('comp_id'), get('asym_id')
        el = d.get('type_symbol', '').upper()
        if len(res) > 3 or len(chain) > 1 or len(out) >= 99999:
            raise ValueError('This structure does not fit PDB format '
                             '(long chain or residue name, or too many atoms)')
        if len(name) < 4 and len(el) < 2:
            name = ' ' + name
        blank = lambda k: '' if d.get(k, '.') in ('.', '?') else d[k]
        out.append('%-6s%5d %-4s%1s%3s %1s%4s%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s' % (
            d.get('group_PDB', 'ATOM'), len(out) + 1, name, blank('label_alt_id'),
            res, chain, get('seq_id'), blank('pdbx_PDB_ins_code'),
            float(d['Cartn_x']), float(d['Cartn_y']), float(d['Cartn_z']),
            float(d.get('occupancy', 1)), float(d.get('B_iso_or_equiv', 0)), el))
    if not out:
        raise ValueError('No atoms found in mmCIF file')
    return '\n'.join(out)


def fetch(source, code, folder):
    """Download a structure and return the saved file path."""
    code = code.strip()
    if not re.match(r'^[A-Za-z0-9_-]+$', code):
        raise ValueError('Enter a PDB ID or UniProt accession')
    if source == 'AlphaFold (UniProt ID)':
        info = json.loads(urlopen('https://alphafold.ebi.ac.uk/api/prediction/'
                                  + code.upper(), timeout=30).read().decode('utf-8'))
        urls = [info[0]['pdbUrl']]
    elif source == 'PDBe':
        base = 'https://www.ebi.ac.uk/pdbe/entry-files/download/'
        urls = [base + 'pdb%s.ent' % code.lower(), base + '%s.cif' % code.lower()]
    else:
        base = 'https://files.rcsb.org/download/'
        urls = [base + code.upper() + '.pdb', base + code.upper() + '.cif']
    for i, url in enumerate(urls):
        try:
            data = urlopen(url, timeout=30).read()
            break
        except Exception:
            if i == len(urls) - 1:
                raise
    if not os.path.isdir(folder):
        os.makedirs(folder)
    path = os.path.join(folder, url.rsplit('/', 1)[1])
    with open(path, 'wb') as f:
        f.write(data)
    return path


def dist2(a, b):
    return sum((i - j) ** 2 for i, j in zip(a, b))


class Viewer(tk.Canvas):
    CHAINS = ['#40c97b', '#5cc8fa', '#c792ea', '#f6c177', '#f7768e', '#9ece6a']
    ELEMENTS = {'N': '#4d7cff', 'O': '#ff5555', 'S': '#e6c229', 'P': '#ff9933',
                'C': '#cccccc'}

    def __init__(self, parent, metals):
        tk.Canvas.__init__(self, parent, bg='black', highlightthickness=0)
        self.metals = metals
        self.bonds, self.dots, self.points = [], [], []
        self.ax, self.ay, self.zoom, self.last = 0.0, 0.0, 1.0, (0, 0)
        self.bind('<Configure>', lambda e: self.draw())
        self.bind('<ButtonPress-1>', self._press)
        self.bind('<B1-Motion>', self._drag)
        self.bind('<MouseWheel>', lambda e: self._scale(e.delta > 0))
        self.bind('<Button-4>', lambda e: self._scale(True))
        self.bind('<Button-5>', lambda e: self._scale(False))

    def _press(self, e):
        self.last = (e.x, e.y)

    def _drag(self, e):
        self.ay += (e.x - self.last[0]) * 0.01
        self.ax += (e.y - self.last[1]) * 0.01
        self.last = (e.x, e.y)
        self.draw()

    def _scale(self, up):
        self.zoom *= 1.15 if up else 1 / 1.15
        self.draw()
        return 'break'

    def load(self, lines, water):
        atoms = []
        for l in lines:
            if l.startswith('ENDMDL'):
                break
            if l[:6].strip() in ('ATOM', 'HETATM') and l[16:17] in (' ', 'A'):
                res = l[17:20].strip().upper()
                el = l[76:78].strip().upper() or l[12:14].strip(' 0123456789')[:1]
                atoms.append(dict(
                    p=(float(l[30:38]), float(l[38:46]), float(l[46:54])),
                    el=el, res=res, key=l[17:27], chain=l[21:22],
                    name=l[12:16].strip(), het=l.startswith('HETATM'),
                    wat=res in water))
        self.bonds, self.dots = [], []
        metal = [a for a in atoms if a['el'] in self.metals]
        site = set(a['key'] for a in atoms
                   if a['el'] in ('N', 'O', 'S') and not a['wat']
                   and any(dist2(a['p'], m['p']) <= 7.84 for m in metal))
        chains, prev, groups = {}, None, {}
        for a in atoms:
            colour = self.CHAINS[chains.setdefault(a['chain'], len(chains)) % 6]
            if a['wat']:
                if a['el'] == 'O':
                    self.dots.append((a, '#ff5555', 1.5))
                continue
            if a['el'] in self.metals:
                self.dots.append((a, '#e8913a', 7))
            if a['name'] == 'CA' and a['el'] == 'C':
                if prev and prev['chain'] == a['chain'] and dist2(prev['p'], a['p']) < 20:
                    self.bonds.append((prev, a, colour, 3))
                prev = a
            if a['el'] != 'H' and (a['het'] or a['key'] in site):
                groups.setdefault(a['key'], []).append(a)
        for g in groups.values():
            for i, a in enumerate(g):
                for b in g[i + 1:]:
                    if (a['el'] not in self.metals and b['el'] not in self.metals
                            and dist2(a['p'], b['p']) < 3.6):
                        self.bonds.append((a, b, self.ELEMENTS.get(b['el'], '#aaaaaa'), 2))
        self.points = atoms
        if atoms:
            n = float(len(atoms))
            self.centre = [sum(a['p'][i] for a in atoms) / n for i in range(3)]
            self.radius = max(dist2(a['p'], self.centre) for a in atoms) ** 0.5 or 1.0
        self.draw()

    def reset(self):
        self.ax, self.ay, self.zoom = 0.0, 0.0, 1.0
        self.draw()

    def draw(self, removed=None):
        if removed is not None:
            self.hidden = removed
        self.delete('all')
        if not self.points:
            return
        w, h = self.winfo_width(), self.winfo_height()
        k = 0.47 * min(w, h) / self.radius * self.zoom
        cx, sx = math.cos(self.ax), math.sin(self.ax)
        cy, sy = math.cos(self.ay), math.sin(self.ay)

        def view(a):
            x, y, z = [a['p'][i] - self.centre[i] for i in range(3)]
            x, z = x * cy + z * sy, z * cy - x * sy
            y, z = y * cx - z * sx, y * sx + z * cx
            return w / 2 + k * x, h / 2 - k * y, z

        hidden = getattr(self, 'hidden', set())
        items = []
        for a, b, colour, width in self.bonds:
            if a['key'] not in hidden and b['key'] not in hidden:
                p, q = view(a), view(b)
                items.append(((p[2] + q[2]) / 2, 0, (p[0], p[1], q[0], q[1]), colour, width))
        for a, colour, r in self.dots:
            if a['key'] not in hidden:
                x, y, z = view(a)
                items.append((z, 1, (x - r, y - r, x + r, y + r), colour, 0))
        for z, kind, xy, colour, width in sorted(items, key=lambda i: i[0]):
            if kind:
                self.create_oval(*xy, fill=colour, outline='')
            else:
                self.create_line(*xy, fill=colour, width=width)


def _cif_values(text, tag):
    """All values of one mmCIF tag, from either a single item or a loop."""
    token = re.compile(r"""^;(.*?)^;|'(.*?)'(?=\s|$)|"(.*?)"(?=\s|$)|(\S+)""", re.M | re.S)
    cat, item = tag.split('.')
    for block in re.split(r'^#.*$', text, flags=re.M):
        if not re.search(r'^%s\.' % re.escape(cat), block, re.M):
            continue
        t = [''.join(m) for m in token.findall(block)]
        if t and t[0] == 'loop_':
            names = []
            for x in t[1:]:
                if not x.startswith(cat + '.'):
                    break
                names.append(x)
            vals = t[1 + len(names):]
            found = vals[names.index(tag)::len(names)] if tag in names else []
        else:
            found = [t[i + 1] for i in range(len(t) - 1) if t[i] == tag]
        return [' '.join(v.split()) for v in found if v not in ('?', '.')]
    return []


def protein_info(text, is_cif):
    """Name, source organism and method, as written in the structure file."""
    if is_cif:
        get = lambda *tags: [v for t in tags for v in _cif_values(text, t)]
        title = get('_struct.title')
        names = get('_entity.pdbx_description')
        organism = get('_entity_src_gen.pdbx_gene_src_scientific_name',
                       '_entity_src_nat.pdbx_organism_scientific',
                       '_entity_src_syn.organism_scientific')
        host = get('_entity_src_gen.pdbx_host_org_scientific_name')
        method = get('_exptl.method')
        res = get('_refine.ls_d_res_high', '_em_3d_reconstruction.resolution')
    else:
        def record(key):
            return ' '.join(l[10:80].strip() for l in text.splitlines()
                            if l.startswith(key))
        def field(key, name):
            return re.findall(name + r':\s*([^;]+)', record(key))
        title = [record('TITLE')]
        names = field('COMPND', 'MOLECULE')
        organism = field('SOURCE', 'ORGANISM_SCIENTIFIC')
        host = field('SOURCE', 'EXPRESSION_SYSTEM')
        method = [record('EXPDTA')]
        res = re.findall(r'^REMARK   2 RESOLUTION\.\s+([\d.]+)', text, re.M)
    def join(values):
        seen = []
        for v in values:
            v = v.strip()
            if v and v.lower() != 'water' and v not in seen:
                seen.append(v)
        return ', '.join(seen[:4])
    rows = [('Title', join(title)), ('Molecule', join(names)),
            ('Source organism', join(organism)), ('Expressed in', join(host)),
            ('Method', join(method)),
            ('Resolution', join(res) + ' A' if join(res) else '')]
    return '\n'.join('%s: %s' % r for r in rows if r[1])
