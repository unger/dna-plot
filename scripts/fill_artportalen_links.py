"""Fill Länk (artportalen URL) in 'Dna svar.ods' for a Projekt, matching Samlings-nummer
against an Artportalen project export (xlsx). Edits content.xml in place (keeps formatting).
Usage: python -I scripts/fill_artportalen_links.py <ods> <export.xlsx> <projekt> [--write]"""
import re, sys, zipfile, shutil, html, openpyxl
ods, xlsx, proj = sys.argv[1:4]; write = '--write' in sys.argv
accept = {a[9:] for a in sys.argv if a.startswith('--accept=')}  # --accept=sn1,sn2 (reviewed mismatches)
accept = set(','.join(accept).split(',')) if accept else set()
ws = openpyxl.load_workbook(xlsx, read_only=True).active
rows = list(ws.iter_rows(values_only=True))
hi = next(i for i, r in enumerate(rows) if r and r[0] == 'Skyddat fynd')
H = rows[hi]; ix = {}
for i, h in enumerate(H): ix.setdefault(h, i)
ap = {}
for r in rows[hi+1:]:
    if r[ix['Id']] is None: continue
    ap.setdefault(str(r[ix['Samlings-nummer']]).strip(), []).append(r)
z = zipfile.ZipFile(ods); s = z.read('content.xml').decode('utf-8')
CELL = re.compile(r'<table:table-cell\b[^>]*?/>|<table:table-cell\b[^>]*?>.*?</table:table-cell>', re.S)
ROW = re.compile(r'<table:table-row\b[^>]*>.*?</table:table-row>', re.S)
def txt(c): return html.unescape(re.sub(r'<[^>]+>', '', ''.join(re.findall(r'<text:p>(.*?)</text:p>', c, re.S))))
def rep(c): m = re.search(r'table:number-columns-repeated="(\d+)"', c); return int(m.group(1)) if m else 1
def norm(x): return re.sub(r'\W', '', (x or '').lower())
def sp(x): return norm(re.sub(r'\?', '', x or ''))
def locok(a, b):  # ods lokal is often a short form of the Artportalen one
    a, b = norm(a), norm(b)
    return bool(a) and (a in b or b in a)
stats = dict(ok=0, bad=[], missing=[], had=0); used = set(); first = True
def fix(m):
    global first
    row = m.group(0)
    cells = CELL.findall(row)
    if not cells: return row
    # locate cells for cols 0..14
    col = 0; info = {}; pos = []
    for k, c in enumerate(cells):
        n = rep(c)
        for j in range(col, min(col+n, 15)): info[j] = (k, c)
        col += n
        if col > 15: break
    if first and 2 in info and txt(info[2][1]) == 'Projekt':
        assert txt(info[6][1]) == 'Länk' and txt(info[14][1]) == 'Samlings-nummer'; first = False; return row
    if 2 not in info or txt(info[2][1]) != proj: return row
    sn = txt(info[14][1]).strip(); idv = txt(info[3][1])
    if sn not in ap: stats['missing'].append(idv + ' ' + sn); return row
    cand = ap[sn]
    if len(cand) > 1: stats['bad'].append(f'{idv} {sn}: {len(cand)} matches in export'); return row
    a = cand[0]
    sci = txt(info[9][1]); loc = txt(info[10][1]); dt = txt(info[12][1])
    issues = []; warn = []
    ds = a[ix['Startdatum']]; ds = ds.strftime('%Y-%m-%d') if hasattr(ds, 'strftime') else str(ds)[:10]
    odsd = re.search(r'office:date-value="([^"]+)"', info[12][1]); odsd = odsd.group(1)[:10] if odsd else ''
    if ds != odsd: issues.append(f'datum {odsd} vs {ds}')
    ea = sp(a[ix['Vetenskapligt namn']]); oa = sp(sci)
    if ea != oa and not (ea.startswith(oa) or oa.startswith(ea)) and oa != 'coleophora': issues.append(f'art {sci!r} vs {a[ix["Vetenskapligt namn"]]!r}')
    if not locok(loc, a[ix['Lokalnamn']]): warn.append(f'lokal {loc!r} vs {a[ix["Lokalnamn"]]!r}')
    stats.setdefault('warn', []).extend([f'{idv} {sn}: {w}' for w in warn])
    if sn in accept: issues = []  # manually reviewed
    if issues: stats['bad'].append(f'{idv} {sn}: ' + '; '.join(issues)); return row
    used.add(sn)
    url = f'https://www.artportalen.se/Sighting/{a[ix["Id"]]}'
    k, c = info[6]
    if txt(c): stats['had'] += 1; return row
    style = re.search(r'table:style-name="[^"]*"', c); st = (' ' + style.group(0)) if style else ''
    n = rep(c)
    new = f'<table:table-cell{st} office:value-type="string" calcext:value-type="string"><text:p>{html.escape(url, quote=False)}</text:p></table:table-cell>'
    if n > 1: new += f'<table:table-cell{st}' + (f' table:number-columns-repeated="{n-1}"' if n > 2 else '') + '/>'
    # replace the k-th cell in row
    cnt = [-1]
    def sub(mm):
        cnt[0] += 1
        return new if cnt[0] == k else mm.group(0)
    stats['ok'] += 1
    return CELL.sub(sub, row)
s2 = ROW.sub(fix, s)
print('filled', stats['ok'], 'already had', stats['had'])
print('missing in export:', stats['missing']); print('locality differs (date+species match):'); [print(' ', w) for w in stats.get('warn', [])]; print('mismatch:'); [print(' ', b) for b in stats['bad']]
print('export rows unused:', [k for k in ap if k not in used])
if write:
    out = ods + '.new'
    with zipfile.ZipFile(out, 'w') as zo:
        for it in z.infolist():
            d = s2.encode('utf-8') if it.filename == 'content.xml' else z.read(it.filename)
            zo.writestr(it, d, compress_type=it.compress_type)
    z.close(); shutil.move(out, ods)
