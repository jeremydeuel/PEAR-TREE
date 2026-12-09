import sys, openpyxl, re, os
wb = openpyxl.load_workbook(sys.argv[1], read_only=True, data_only=True)
out = sys.argv[2]
for s in ['fig2','supp_fig8']:
    ws = wb[s]; cur=None; d={}
    for row in ws.iter_rows(values_only=True):
        row = list(row)+[None,None]
        if row[0] is not None and row[1] is None:
            print('  note row', s, str(row[0])[:200]); continue
        if row[0] is not None: cur=str(row[0]).strip(); d[cur]=''
        if row[1] is not None and cur: d[cur]+=re.sub(r'\s+','',str(row[1]))
    for k,v in d.items():
        tips = re.findall(r'[(,]([^(),:;]+)', v)
        print(s, k, 'len',len(v), 'ntips',len(tips), 'balanced', v.count('(')==v.count(')'), 'ends;', v.endswith(';'), 'brlen', ':' in v, tips[:3])
        open(os.path.join(out, f'{s}.{k}.raw.nwk'),'w').write(v+'\n')
