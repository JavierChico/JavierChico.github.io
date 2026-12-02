"""Write redirect stubs so URLs from the old Jekyll site keep working.

Edit REDIRECTS (old path -> new URL) and rerun:
    /opt/miniconda3/envs/basic/bin/python build_redirects.py
A path ending in '/' becomes '<path>/index.html'; other paths are written as given.
"""
from pathlib import Path
import html

ROOT = Path(__file__).resolve().parent

REDIRECTS = {
    'about/': '/',
    'about.html': '/',
    'research/': '/research.html',
    'teaching/': '/teaching.html',
    'teaching/2023-fall-teaching-1.html': '/teaching.html',
    'teaching/2023-fall-teaching-2.html': '/teaching.html',
    'teaching/2024-spring-teaching-1.html': '/teaching.html',
    'teaching/2025-spring-teaching-1.html': '/teaching.html',
    'portfolio/': '/projects.html',
    'portfolio/MSc_thesis/': '/projects.html',
    'portfolio/centrality_review/': '/projects.html',
    'portfolio/nonlinear_diffusion/': '/projects.html',
    'portfolio/nonlinear_dynamics/': '/projects.html',
    'portfolio/snake_patterns/': '/projects.html',
    'gallery_simulations/': '/projects.html',
    'year-archive/': '/writing.html',
    'wordpress/blog-posts/': '/writing.html',
    'gallery/': '/gallery.html',
    'gallery_academic/': '/gallery.html',
    'gallery_personal/': '/gallery.html',
    'cv/': '/assets/cv-javier-chico.pdf',
    'resume.html': '/assets/cv-javier-chico.pdf',
    'talks/': '/research.html',
    'talks/2024-06-13-talk-1.html': '/research.html',
    'talks/2014-08-01-poster.html': '/research.html',
    'talks/2025-03-20-APS/': '/research.html',
    'sitemap/': '/',
}

PAGE = """<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>Page moved</title>
<link rel="canonical" href="{url}"><meta name="robots" content="noindex">
<meta http-equiv="refresh" content="0; url={url}"></head>
<body><p>This page has moved: <a href="{url}">continue</a>.</p></body></html>
"""

for old, new in REDIRECTS.items():
    target = ROOT / (old + 'index.html' if old.endswith('/') else old)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(PAGE.format(url=html.escape(new)), encoding='utf-8')
print(f'Wrote {len(REDIRECTS)} redirects.')
