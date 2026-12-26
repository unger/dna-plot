import xlrd,json,re,glob
FILES=['2024_1_DNA_Unger_fynddata','2025_1_DNA_Unger_fynddata','2025_2_DNA_Unger_2_fynddata','2025_3_DNA_Unger_3_fynddata','2026_1_April_Unger_fynddata']
IDC={'Id','Id2','ID','ID:s','ID2:s','ID test 1','ID test 2','Prov'}
def build():
    X={}  # lab id -> list of (file, getter dict)
    for f in FILES:
        ws=xlrd.open_workbook(f'tmp/{f}.xls').sheet_by_index(0);H=ws.row_values(0)
        for r in range(1,ws.nrows):
            row={h:str(ws.cell_value(r,i)).strip() for i,h in enumerate(H) if h not in H[:i]}
            for h in IDC:
                v=row.get(h,'')
                v=re.sub(r'^SL','',v)
                if re.fullmatch(r'\d{3}_[A-H]\d{1,2}',v): X.setdefault(v,[]).append((f,r,row))
    return X
def derive(row):
    al=row.get('Ålder-Stadium',''); k=row.get('Kön','').lower(); c=row.get('Publik kommentar','').replace('\n',' ')
    st={'larv/nymf':'larv','imago/adult':'imago','':''}[al]; note=[]
    hatched=re.search(r'(?i)kläckt|kläckta|kläcktes|kläckning',c) and not re.search(r'(?i)(misslyckad|misslyckades)\s*kläckning|kläckning\s*(misslyckad|misslyckades)|ej kläckt',c)
    m=re.findall(r'(?i)\b(hanar|hane|hona)\b[^.]{0,12}kläck',c)+re.findall(r'(?i)kläcktes (?:en )?(hane|hona)',c)
    sexes={('hane' if s.lower().startswith('han') else 'hona') for s in m}
    if hatched and re.search(r'(?i)kläck(t|ta|tes)\b',c):
        if st!='imago': note.append('hatched->imago'); st='imago'
        if sexes and not k:
            if len(sexes)==1:
                k=sexes.pop(); 
                if re.search(r'(?i)troligen hane|troligen hona',c): k+='?'
                note.append('kön from comment')
            else: note.append('AMBIG sexes '+str(sexes))
    if k and st!='imago': st='imago'
    return k,st,note,c
