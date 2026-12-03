import re, html, sys

def inline(s):
    s = html.escape(s)
    s = re.sub(r'`([^`]+)`', r'<code>\1</code>', s)
    s = re.sub(r'\*\*([^*]+)\*\*', r'<strong>\1</strong>', s)
    s = re.sub(r'(?<!\*)\*([^*]+)\*(?!\*)', r'<em>\1</em>', s)
    return s

def convert(md):
    lines = md.split('\n')
    out = []; i = 0
    def is_bullet(l): return re.match(r'^\s*[-*]\s+', l)
    def is_num(l):    return re.match(r'^\s*\d+\.\s+', l)
    while i < len(lines):
        ln = lines[i]
        # fenced code
        if ln.startswith('```'):
            i += 1; buf = []
            while i < len(lines) and not lines[i].startswith('```'):
                buf.append(html.escape(lines[i])); i += 1
            out.append('<pre>' + '\n'.join(buf) + '</pre>'); i += 1
            continue
        # table
        if ln.startswith('|') and i+1 < len(lines) and set(lines[i+1].replace('|','').replace('-','').replace(':','').strip()) <= set():
            hdr = [c.strip() for c in ln.strip().strip('|').split('|')]
            i += 2; rows = []
            while i < len(lines) and lines[i].startswith('|'):
                rows.append([c.strip() for c in lines[i].strip().strip('|').split('|')]); i += 1
            t = '<table><thead><tr>' + ''.join('<th>'+inline(h)+'</th>' for h in hdr) + '</tr></thead><tbody>'
            for r in rows:
                t += '<tr>' + ''.join('<td>'+inline(c)+'</td>' for c in r) + '</tr>'
            out.append(t + '</tbody></table>')
            continue
        # heading
        m = re.match(r'^(#{1,4})\s+(.*)$', ln)
        if m:
            lv = len(m.group(1)); out.append(f'<h{lv}>{inline(m.group(2))}</h{lv}>'); i += 1; continue
        if ln.strip() == '---':
            out.append('<hr/>'); i += 1; continue
        if ln.strip() == '':
            i += 1; continue
        # blockquote (collect consecutive > lines, allow blank-less continuation)
        if ln.lstrip().startswith('>'):
            buf = []
            while i < len(lines) and lines[i].lstrip().startswith('>'):
                buf.append(re.sub(r'^\s*>\s?', '', lines[i])); i += 1
            out.append('<blockquote><p>' + inline(' '.join(buf)) + '</p></blockquote>'); continue
        # lists (bullet or ordered), with indented continuation lines
        if is_bullet(ln) or is_num(ln):
            ordered = bool(is_num(ln))
            items = []
            while i < len(lines):
                if is_bullet(lines[i]) or is_num(lines[i]):
                    items.append(re.sub(r'^\s*(?:[-*]|\d+\.)\s+', '', lines[i])); i += 1
                elif items and lines[i].strip() and lines[i].startswith((' ', '\t')):
                    items[-1] += ' ' + lines[i].strip(); i += 1
                else:
                    break
            tag = 'ol' if ordered else 'ul'
            out.append('<%s>' % tag + ''.join('<li>'+inline(x)+'</li>' for x in items) + '</%s>' % tag)
            continue
        # paragraph
        para = [ln]; i += 1
        while i < len(lines) and lines[i].strip() \
              and not re.match(r'^(#{1,4}\s|\||```|---|>|\s*[-*]\s|\s*\d+\.\s)', lines[i]):
            para.append(lines[i]); i += 1
        out.append('<p>' + inline(' '.join(para)) + '</p>')
    return '\n'.join(out)

CSS = """
body{max-width:860px;margin:2em auto;padding:0 1.2em;font-family:Georgia,"Songti SC",serif;
line-height:1.75;color:#1a1a1a;background:#fbfbf9}
h1{font-size:1.7em;border-bottom:2px solid #333;padding-bottom:.3em;margin-top:1.6em}
h2{font-size:1.35em;margin-top:1.8em;color:#222;border-bottom:1px solid #ddd;padding-bottom:.2em}
h3{font-size:1.12em;margin-top:1.4em;color:#333}
h4{font-size:1.02em;margin-top:1.2em;color:#444}
pre{background:#f4f4f0;border-left:3px solid #bbb;padding:.7em 1em;overflow-x:auto;
font-family:"SF Mono",Menlo,monospace;font-size:.86em;line-height:1.5}
code{font-family:"SF Mono",Menlo,monospace;font-size:.9em;background:#f2f2ee;padding:.08em .25em;border-radius:3px}
pre code{background:none;padding:0}
table{border-collapse:collapse;margin:1em 0;font-size:.92em;width:100%}
th,td{border:1px solid #ccc;padding:.35em .6em;text-align:left}
th{background:#eee;font-weight:600}
tbody tr:nth-child(even){background:#f7f7f4}
hr{border:none;border-top:1px solid #ddd;margin:2em 0}
blockquote{border-left:3px solid #bbb;margin:1em 0;padding:.2em 1em;color:#555;background:#f6f6f2}
ul{margin:.6em 0 .6em 1.2em}
p{margin:.8em 0}
"""

md = open(sys.argv[1], encoding='utf-8').read()
title = '哥德巴赫误差场的乘性结构'
html_out = f"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title><style>{CSS}</style></head><body>
{convert(md)}
</body></html>"""
open(sys.argv[2], 'w', encoding='utf-8').write(html_out)
print("written", sys.argv[2], len(html_out))
