#!/usr/bin/env python3
"""Render Markdown posts into the shared static layout; run with conda basic."""
from pathlib import Path
import datetime
import html
import re
import yaml
import mistune

ROOT = Path(__file__).resolve().parent
render = mistune.create_markdown(escape=False, plugins=['table', 'strikethrough'])
source = ROOT / 'content' / 'posts'
entries = []
for post in sorted(source.glob('*.md')):
    text = post.read_text(encoding='utf-8')
    if not text.startswith('---\n'):
        raise ValueError(f'{post}: missing YAML front matter')
    _, header, body = text.split('---', 2)
    meta = yaml.safe_load(header)
    title, date, permalink = meta['title'], str(meta['date']), meta['permalink']
    if datetime.date.fromisoformat(date) > datetime.date.today():
        continue
    if not re.fullmatch(r'/posts/[A-Za-z0-9_/-]+/', permalink) or '..' in permalink:
        raise ValueError(f'{post}: invalid permalink')
    target = ROOT / permalink.lstrip('/') / 'index.html'
    target.parent.mkdir(parents=True, exist_ok=True)
    prefix = '../' * len(target.parent.relative_to(ROOT).parts)
    # Protect mathematics from Markdown's interpretation of underscores and slashes.
    parts = re.split(r'(```[^\n]*\n[\s\S]*?```)', body)
    formulas = []
    pattern = re.compile(r'\$\$[\s\S]+?\$\$|\\\\\([\s\S]+?\\\\\)|(?<!\$)\$(?!\$)[^\n$]+?\$(?!\$)')
    def protect(match):
        formulas.append(match.group().replace('\\\\(', '\\(').replace('\\\\)', '\\)'))
        return f'MATHPLACEHOLDER{len(formulas)-1}END'
    for i in range(0, len(parts), 2):
        parts[i] = pattern.sub(protect, parts[i])
    body_html = render(''.join(parts))
    for i, formula in enumerate(formulas):
        body_html = body_html.replace(f'MATHPLACEHOLDER{i}END', html.escape(formula, quote=False))
    # Local copies of figures, videos and posts work on a server and when opened as files.
    body_html = body_html.replace('https://javierchico.github.io/posts/', prefix + 'posts/')
    body_html = re.sub(r'(href="[^"]*/posts/[^"]*/)(")', r'\1index.html\2', body_html)
    body_html = re.sub(r'((?:href|src)=\")/(images|videos|posts)/', lambda m: m.group(1) + prefix + m.group(2) + '/', body_html)
    nav = ''.join(f'<a href="{prefix}{section}.html">{label}</a>' for section, label in [('research','Research'),('projects','Projects'),('writing','Writing'),('gallery','Field notes')])
    page = f'''<!doctype html><html lang="en"><head><script>try{{const t=localStorage.getItem('theme');if(t==='light'||t==='dark')document.documentElement.dataset.theme=t}}catch{{}}</script><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><meta name="color-scheme" content="light dark"><title>{html.escape(title)} — Javier Chico Vázquez</title><link rel="stylesheet" href="{prefix}style.css"><script src="{prefix}script.js" defer></script><script>window.MathJax={{tex:{{inlineMath:[['$','$'],['\\\\(','\\\\)']],displayMath:[['$$','$$'],['\\\\[','\\\\]']]}},svg:{{fontCache:'global'}}}};</script><script defer src="https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-svg.js"></script></head><body><header class="header"><a class="wordmark" href="{prefix}index.html">Javier Chico Vázquez</a><nav aria-label="Main navigation">{nav}<a href="{prefix}teaching.html">Teaching</a><a href="{prefix}assets/cv-javier-chico.pdf">CV</a><a href="mailto:chicovazquez@maths.ox.ac.uk">Contact</a></nav><button class="theme-toggle" type="button" aria-label="Change colour theme"><span class="theme-icon" aria-hidden="true">◐</span><span class="theme-label">Theme</span></button></header><main class="wrap article-wrap"><a class="back-link" href="{prefix}writing.html">← All writing</a><header class="article-header"><p class="eyebrow">{html.escape(date)} / WRITING</p><h1>{html.escape(title)}</h1></header><article class="article-body">{body_html}</article></main><footer class="footer wrap"><a class="wordmark" href="{prefix}index.html">Javier Chico Vázquez</a><div class="footer-right"><a href="mailto:chicovazquez@maths.ox.ac.uk">Email</a><span>© <span data-year></span> Javier Chico Vázquez</span></div></footer></body></html>'''
    target.write_text(page, encoding='utf-8')
    entries.append((date, title, permalink))
    print(f'{post.name} -> {target.relative_to(ROOT)}')

listing = ROOT / 'writing.html'
page = listing.read_text(encoding='utf-8')
start, end = '<!-- POSTS START -->', '<!-- POSTS END -->'
if page.count(start) != 1 or page.count(end) != 1:
    raise ValueError('writing.html needs one pair of post markers')
cards = []
for date, title, permalink in sorted(entries, reverse=True):
    href = permalink.lstrip('/') + 'index.html'
    cards.append(f'<article class="detail-card"><p class="eyebrow">{html.escape(date)}</p><h3>{html.escape(title)}</h3><a href="{html.escape(href, quote=True)}">Read the post ↗</a></article>')
page = page.split(start)[0] + start + '\n' + '\n'.join(cards) + '\n' + end + page.split(end)[1]
listing.write_text(page, encoding='utf-8')
