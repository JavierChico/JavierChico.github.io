"""Write sitemap.xml and robots.txt for Google Search Console.

Lists every HTML page except redirects, noindex pages, 404 and verification files.
Run after the other builders:  /opt/miniconda3/envs/basic/bin/python build_sitemap.py
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SITE = 'https://javierchico.github.io/'
SKIP = {'404.html'}

urls = []
for page in sorted(ROOT.rglob('*.html')):
    rel = page.relative_to(ROOT).as_posix()
    if rel.startswith(('.', '_site/')) or rel in SKIP or rel.startswith('google'):
        continue
    text = page.read_text(encoding='utf-8', errors='ignore')
    if 'http-equiv="refresh"' in text or 'noindex' in text:
        continue
    if rel == 'index.html':
        rel = ''
    elif rel.endswith('/index.html'):
        rel = rel[:-len('index.html')]
    urls.append(SITE + rel)

(ROOT / 'sitemap.xml').write_text(
    '<?xml version="1.0" encoding="UTF-8"?>\n'
    '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
    + ''.join(f'  <url><loc>{u}</loc></url>\n' for u in urls)
    + '</urlset>\n', encoding='utf-8')
(ROOT / 'robots.txt').write_text(f'User-agent: *\nAllow: /\n\nSitemap: {SITE}sitemap.xml\n', encoding='utf-8')
print(f'Wrote sitemap.xml with {len(urls)} pages.')
