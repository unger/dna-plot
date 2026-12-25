"""Add 'Kön' and 'Stadie' columns (inserted before Substrat, index 13) to 'Dna svar.ods' for one Projekt, from a lab xls
(columns Id, Prov=Samlings-nummer, Kön = Hane/Hona/larv/puppa). Hane/Hona -> stadie imago.
Usage: python -I scripts/add_kon_stadie.py <ods> <xls> <projekt> [--write]"""
import re, sys, zipfile, shutil, html, xlrd
ods, xls, proj = sys.argv[1:4]; write = '--write' in sys.argv
ws = xlrd.open_workbook(xls).sheet_by_index(0)
H = ws.row_values(0); ci = {h: i for i, h in enumerate(H) if h not in H[:i]}
X = {ws.cell_value(i, ci['Id']): ws.row_values(i) for i in range(1, ws.nrows)}
def conv(v):
    v = str(v).strip().lower()
    if v in ('hane', 'hona', 'hona?', 'hane?'): return v, 'imago'
    if v in ('larv', 'puppa'): return '', v
    if v == '': return '', ''
    raise SystemExit('unknown Kön value: ' + v)
z = zipfile.ZipFile(ods); s = z.read('content.xml').decode('utf-8')
CELL = re.compile(r'<table:table-cell\b[^>]*?/>|<table:table-cell\b[^>]*?>.*?</table:table-cell>', re.S)
ROW = re.compile(r'<table:table-row\b[^>]*>.*?</table:table-row>', re.S)
def txt(c): return html.unescape(re.sub(r'<[^>]+>', '', ''.join(re.findall(r'<text:p>(.*?)</text:p>', c, re.S))))
def rep(c): m = re.search(r'table:number-columns-repeated="(\d+)"', c); return int(m.group(1)) if m else 1
def mk(v, style=''):
    if not v: return f'<table:table-cell{style}/>'
    return f'<table:table-cell{style} office:value-type="string" calcext:value-type="string"><text:p>{v}</text:p></table:table-cell>'
done = []; hdr = [False]
INS = 13  # insert before Substrat
cnt = [0]
def fix(m):
    row = m.group(0); cells = CELL.findall(row)
    if not cells: return row
    col = 0; txts = []; start = None
    for k, c in enumerate(cells):
        n = rep(c)
        if col <= INS < col + n: start = (k, col, n, c)
        if col < 23: txts += [txt(c)] * min(n, 23 - col)
        col += n
    if start is None or len(txts) < 15 or not txts[2]: return row
    k, c0, n, c = start; cnt[0] += 1
    if not hdr[0] and txts[2] == 'Projekt':
        assert txts[22] == 'Data2' and txts[13] == 'Substrat'; hdr[0] = True; vals = ('Kön', 'Stadie'); st = ' table:style-name="ce7"'
    elif txts[2] == proj:
        x = X[txts[3]]; assert x[ci['Prov']] == txts[14], (txts[3], x[ci['Prov']], txts[14])
        vals = conv(x[ci['Kön']]); st = ''; done.append((txts[3], *vals))
    else: vals = ('', ''); st = ''
    before = INS - c0; after = n - before
    def rp(cell, cnt):  # copy of cell with given repeat count
        cell = re.sub(r' table:number-columns-repeated="\d+"', '', cell)
        if cnt > 1: cell = re.sub(r'^<table:table-cell', f'<table:table-cell table:number-columns-repeated="{cnt}"', cell)
        return cell
    new = (rp(c, before) if before else '') + mk(vals[0], st) + mk(vals[1], st) + (rp(c, after) if after else '')
    i = [-1]
    def sub(mm):
        i[0] += 1; return new if i[0] == k else mm.group(0)
    row2 = CELL.sub(sub, row)
    # keep the sheet at its original width (max 16384 columns): trim the trailing empty repeat by 2
    last = CELL.findall(row2)[-1]; r = rep(last); assert r > 2
    last2 = re.sub(r'table:number-columns-repeated="\d+"', f'table:number-columns-repeated="{r-2}"', last, 1)
    q = row2.rindex(last)
    return row2[:q] + last2 + row2[q+len(last):]
s2 = ROW.sub(fix, s)
# column definition (widths), autofilter range (B..W, to last data row) and sort field
s2 = s2.replace('<table:table-column table:style-name="co2" table:number-columns-repeated="3" table:default-cell-style-name="ce3"/>', '<table:table-column table:style-name="co2" table:number-columns-repeated="5" table:default-cell-style-name="ce3"/>', 1)
c15 = '<table:table-column table:style-name="co15" table:number-columns-repeated="15354"/>'
assert s2.count(c15) == 1
s2 = s2.replace(c15, c15.replace('15354', '15352'))
nrows = cnt[0]
s2 = re.sub(r"(B1:&apos;Ark1&apos;\.)U278", lambda m: m.group(1) + 'W' + str(nrows), s2, 1)
s2 = s2.replace('<table:sort-by table:field-number="12"', '<table:sort-by table:field-number="14"', 1)
print('data rows incl header', nrows)
import collections
print('header', hdr[0], 'rows', len(done), collections.Counter((a, b) for _, a, b in done))
if write:
    out = ods + '.new'
    with zipfile.ZipFile(out, 'w') as zo:
        for it in z.infolist():
            zo.writestr(it, s2.encode('utf-8') if it.filename == 'content.xml' else z.read(it.filename), compress_type=it.compress_type)
    z.close(); shutil.move(out, ods)
    import json; d = json.load(open('doc/Dna svar.json', encoding='utf-8')); v = {i: (a, b) for i, a, b in done}
    for r in d:
        kv, sv = v[r['ID']] if r['Projekt'] == proj else ('', '')
        r.pop('Kön', None); r.pop('Stadie', None)
        items = list(r.items()); pos = [k for k, _ in items].index('Substrat')
        items[pos:pos] = [('Kön', kv or None), ('Stadie', sv or None)]
        r.clear(); r.update(items)
    json.dump(d, open('doc/Dna svar.json', 'w', encoding='utf-8', newline=''), ensure_ascii=False, indent=2)
    open('data.js', 'w', encoding='utf-8').write('window.DNA_DATA=' + json.dumps(d, ensure_ascii=False, separators=(',', ':')) + ';')
