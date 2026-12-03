import sys, re
from pypdf import PdfReader

def dump(path, page_no):
    r = PdfReader(path)
    page = r.pages[page_no-1]
    chunks = []
    def visitor(text, cm, tm, font, size):
        if not text.strip(): return
        x = tm[4]; y = tm[5]
        s = size * (tm[0]**2 + tm[1]**2) ** 0.5 if size else size
        chunks.append((round(y,1), round(x,1), round(s,2) if s else 0, text))
    page.extract_text(visitor_text=visitor)
    # group by approximate baseline
    chunks.sort(key=lambda c: (-c[0], c[1]))
    return chunks

if __name__ == '__main__':
    path, pno = sys.argv[1], int(sys.argv[2])
    for y,x,s,t in dump(path, pno):
        print(f"{y:8.1f} {x:8.1f} {s:5.2f} |{t}|")
