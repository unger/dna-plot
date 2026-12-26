"""Set Kön/Stadie for specific IDs in 'Dna svar.ods' + json/data.js. Usage: python -I scripts/set_kon_stadie.py ID=kön,stadie ... | @file (IDs must be unique in the sheet) (e.g. 425_C5=hona,imago 427_A6=,larv)"""
import re, sys, zipfile, shutil, json, html
args = [l.strip() for a in sys.argv[1:] for l in (open(a[1:], encoding='utf-8') if a.startswith('@') else [a]) if l.strip()]  # '@file' = one ID=kön,stadie per line
upd = {a.split('=')[0]: a.split('=')[1].split(',') for a in args}
p = 'doc/Dna svar.ods'; z = zipfile.ZipFile(p); s = z.read('content.xml').decode('utf-8')
CELL = re.compile(r'<table:table-cell\b[^>]*?/>|<table:table-cell\b[^>]*?>.*?</table:table-cell>', re.S)
ROW = re.compile(r'<table:table-row\b[^>]*>.*?</table:table-row>', re.S)
rep = lambda c: int(m.group(1)) if (m := re.search(r'table:number-columns-repeated="(\d+)"', c)) else 1
txt = lambda c: html.unescape(re.sub(r'<[^>]+>', '', c))
mk = lambda v: f'<table:table-cell office:value-type="string" calcext:value-type="string"><text:p>{v}</text:p></table:table-cell>' if v else '<table:table-cell/>'
done = []
def fix(m):
    row = m.group(0); cells = CELL.findall(row); col = 0; pos = {}
    for k, c in enumerate(cells):
        for j in range(col, col + rep(c)): pos[j] = k
        col += rep(c)
        if col > 14: break
    if 3 not in pos or txt(cells[pos[3]]) not in upd: return row
    i = txt(cells[pos[3]]); kon, st = upd[i]
    assert pos[13] != pos[14] and rep(cells[pos[13]]) == rep(cells[pos[14]]) == 1 and not txt(cells[pos[13]]) and not txt(cells[pos[14]]), i
    n = [-1]
    def sub(mm):
        n[0] += 1
        return mk(kon) if n[0] == pos[13] else mk(st) if n[0] == pos[14] else mm.group(0)
    done.append(i); return CELL.sub(sub, row)
s2 = ROW.sub(fix, s); assert sorted(done) == sorted(upd), done
with zipfile.ZipFile(p + '.new', 'w') as zo:
    for it in z.infolist(): zo.writestr(it, s2.encode() if it.filename == 'content.xml' else z.read(it.filename), compress_type=it.compress_type)
z.close(); shutil.move(p + '.new', p)
d = json.load(open('doc/Dna svar.json', encoding='utf-8'))
for r in d:
    if r['ID'] in upd: r['Kön'] = upd[r['ID']][0] or None; r['Stadie'] = upd[r['ID']][1] or None
json.dump(d, open('doc/Dna svar.json', 'w', encoding='utf-8', newline=''), ensure_ascii=False, indent=2)
open('data.js', 'w', encoding='utf-8').write('window.DNA_DATA=' + json.dumps(d, ensure_ascii=False, separators=(',', ':')) + ';')
print('updated', done)
