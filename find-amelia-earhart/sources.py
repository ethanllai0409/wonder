"""Check pinned public PDFs and render a short reading list locally.
Python 3.11+, pypdfium2, Pillow, curl. No private inputs.
"""
import argparse,hashlib,subprocess,time
from pathlib import Path
import pypdfium2 as pdf
NAV='https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/NAVIG/'
docs={
 'ship':('ITASCA.pdf',NAV+'ITASCA.PDF','3c33e18c503193e7e0a8051c98f07e60b13c1e3893d6fb9e1738772347784fb9',[3]),
 'swan':('SWAN.pdf',NAV+'SWAN.PDF','bff12a65cc6f7aeade1ccd3157b8a7e5fe63c0137a33b30ba7d2574bc131bd00',[3]),
 'th':('th.pdf','https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf','e96c39c5bbca95f704f82537ab5c20d8e2cb222762dbb712cb0d579c3512aaf5',[44,45,48,52,76,77,78,93]),
 'island':('how.pdf','https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Logs/HowlandRadioLog.pdf','ff6708698400f8655f08b1d965b5badb0079021d78a81569a43ca7b913400a60',[2]),
 'press':('bell09/source.pdf','https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/BLRTS_ZZ_2210B_Reference_Microfilm_Papers_of_Lt_L_G_Bellarts_USCG_Relating_to_the_Last_Flight_and_Disappearance_of_Amelia_Earhart,_July_2_1937_part_09_of_11.pdf','b625c30e4e76b51ecf76ac5af3094439dcb5eb477bfa4c23bbbf3b47eb30af67',[17]),
 'deck':('deck.pdf','https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf','2bb3f26086c5dcfe3eb2f93e3972e336a667b9387b4d2b0ad921ad7d26cea7d6',[6,7,14,15]),
 'search':('report.pdf','https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_92_A4-3EarhartSearchReport.pdf','2919afd55327908abac0ebb9c954656dbbcfd6277f60f10414272f7fb71d17e6',[22,25,58,59]),
 'cruise':('black.pdf','https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1125/237_A1_6_Box3_Report_of_10th_Cruise_to_American_Equatorial_Islands_of_Jarvis_Howland_Baker.pdf','14a47e5500cd97bf0b3a1dba27181a17a04f2569abe28b6a17616782022c9798',[14,15,54,55])
}
def get(key,root,out):
    name,url,expected,pages=docs[key]
    path=root/name
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix('.part')
    if not path.exists():
        time.sleep(4)
        subprocess.run(['curl','-fsSL','--proto','=https','--retry','2','--retry-all-errors','--retry-delay','12','--max-time','300',
                    '--max-filesize','450000000','--output',str(tmp),url],check=True)
        source=tmp
    else:source=path
    with source.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=expected:
            raise ValueError('Check changed source '+url)
    if source==tmp:tmp.rename(path)
    print(key,url,pages)
    with pdf.PdfDocument(path) as doc:
        for n in pages:
            p=doc[n-1]
            if key in ('ship','swan'):
                for line in p.get_textpage().get_text_range().splitlines():
                    if '06 07 1937 08' in line or '06 07 1937 0930' in line: print(line)
            if out:
                out.mkdir(exist_ok=True,parents=True)
                bm=p.render(scale=2200/max(p.get_size()))
                bm.to_pil().save(out/f'{key}-{n}.png')
                bm.close()
            p.close()
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--root',type=Path,default=Path('sources'))
    ap.add_argument('--render',type=Path)
    ap.add_argument('keys',nargs='*')
    a=ap.parse_args()
    for k in a.keys or docs:get(k,a.root,a.render)

