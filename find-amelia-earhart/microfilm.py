"""Search public NARA Bellarts microfilm locally. No scans redistributed.
Dependencies: curl, pypdfium2, Pillow, tesserocr, local eng.traineddata.
Use positional part numbers, e.g. python microfilm.py 1 2 5.
"""
from pathlib import Path
import sys,subprocess,time,hashlib,re
import pypdfium2 as pdf
import tesserocr as tess
BASE='https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/BLRTS_ZZ_2210B_Reference_Microfilm_Papers_of_Lt_L_G_Bellarts_USCG_Relating_to_the_Last_Flight_and_Disappearance_of_Amelia_Earhart,_July_2_1937_part_'
terms=re.compile(r'volum|gain\b|[aA][. ]?[vV][. ]?[cC]\b|s[ -]?meter|loud.?speaker|head.?phone|attenuat|sensitiv|cgr.?32|ar[- ]?60\b|automat.{0,15}control|signal.{0,8}stren|stren.{0,6}of.{0,6}signal',re.I)
def process(part,api):
    assert 1<=part<=11
    root=Path(f'bell{part:02}')
    root.mkdir(exist_ok=True)
    path=root/'source.pdf'
    if not path.exists():
        tmp=path.with_suffix('.part')
        time.sleep(5)
        subprocess.run(['curl','-fsSL','--proto','=https','--retry','2','--retry-all-errors','--retry-delay','15','--max-time','360',
                        '--max-filesize','450000000','--output',str(tmp),
                        BASE+f'{part:02}_of_11.pdf'],check=True)
        with pdf.PdfDocument(tmp) as doc: assert len(doc)>0
        tmp.replace(path)
    with pdf.PdfDocument(path) as doc,open(path,'rb') as b,open(root/'matches.txt','w',encoding='utf8') as fp:
        print(root,len(doc),hashlib.file_digest(b,'sha256').hexdigest(),flush=True)
        for i,page in enumerate(doc,1):
            out=root/f'{i:03}.txt'
            if not out.exists():
                bm=page.render(scale=2000/max(page.get_size()))
                api.SetImage(bm.to_pil())
                out.write_text(api.GetUTF8Text(),encoding='utf8')
                bm.close()
            page.close()
            for s in out.read_text(encoding='utf8').splitlines():
                if terms.search(s):print(i,s,file=fp,flush=True)
if __name__=='__main__':
    with tess.PyTessBaseAPI(path='.',lang='eng') as api:
        for arg in sys.argv[1:]:
            try:process(int(arg),api)
            except subprocess.CalledProcessError as e:print('Download failed',e,flush=True)

