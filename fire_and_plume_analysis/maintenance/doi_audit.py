"""Audit of the DOIs of all references cited in acp-article.tex and Supplementary_material.tex against Crossref.
Run from Manuscript/ACP_template. Prints entries whose DOI fails or whose Crossref title/year differ from the .bib."""
import re, json, urllib.request, urllib.parse, difflib, sys
bib=open('sn-bibliography.bib').read(); tex=open('acp-article.tex').read()+open('Supplementary_material.tex').read()
cited=set(k.strip() for g in re.findall(r'\\cite[tp]?\*?(?:\[[^\]]*\])*\{([^}]*)\}',tex) for k in g.split(','))
ents=re.findall(r'@(\w+)\{([^,]+),(.*?)\n\}',bib,re.S)
def f(body,k):
    m=re.search(r'\b'+k+r'\s*=\s*[{"]?(.*?)[}"]?\s*,\s*\n',body,re.S|re.I); return re.sub(r'[{}\\]','',m.group(1)) if m else ''
out=[]
for typ,key,body in ents:
    body=body+",\n"
    if key not in cited: continue
    doi=f(body,'doi'); title=f(body,'title'); yr=f(body,'year')
    if not doi: out.append((key,'NO DOI',title[:80],'')); continue
    try:
        r=urllib.request.urlopen('https://api.crossref.org/works/'+urllib.parse.quote(doi,safe=''),timeout=30)
        m=json.load(r)['message']; ct=m['title'][0] if m.get('title') else ''
        sim=difflib.SequenceMatcher(None,title.lower(),re.sub('<[^>]+>','',ct).lower()).ratio()
        cy=m['issued']['date-parts'][0][0]
        flag='OK' if sim>0.8 and str(cy)==yr else 'CHECK'
        out.append((key,flag,f'sim={sim:.2f} bibyear={yr} cryear={cy}',f'BIB: {title[:70]} | CR: {ct[:70]}'))
    except Exception as e:
        out.append((key,'DOI FAIL',doi,str(e)[:40]))
for o in out:
    if o[1]!='OK': print(' | '.join(o))
print('cited',len(cited),'checked',len(out),'OK',sum(o[1]=='OK' for o in out))
