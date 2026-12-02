#!/usr/bin/env python3
"""Build the field-notes map and place pages from content/places/*.md."""
from pathlib import Path
import html
import math
import re
import mistune
import yaml

ROOT = Path(__file__).resolve().parent
render = mistune.create_markdown(escape=False, plugins=['table', 'strikethrough'])
esc = html.escape
places = []
for path in sorted((ROOT / 'content/places').glob('*.md')):
    text = path.read_text(encoding='utf-8')
    match = re.match(r'\A---\s*\n(.*?)\n---\s*\n', text, re.S)
    if not match:
        raise ValueError(f'{path}: missing YAML front matter')
    meta = yaml.safe_load(match.group(1))
    slug = path.stem
    if not re.fullmatch(r'[a-z0-9]+(?:-[a-z0-9]+)*', slug):
        raise ValueError(f'{path}: filename must be a lowercase hyphenated slug')
    lat, lon = float(meta['latitude']), float(meta['longitude'])
    if not (math.isfinite(lat) and math.isfinite(lon) and -90 <= lat <= 90 and -180 <= lon <= 180):
        raise ValueError(f'{path}: invalid coordinates')
    places.append(dict(slug=slug, title=str(meta['title']), lat=lat, lon=lon,
                       description=str(meta.get('description', '')), placeholder=meta.get('placeholder', False),
                       image=str(meta.get('image', '')).lstrip('/'), image_alt=str(meta.get('image_alt', '')),
                       image_credit=str(meta.get('image_credit', '')), body=text[match.end():]))
# Places marked `placeholder: true` are kept as Markdown but not published;
# their generated pages (if any) are removed and rebuilt once the flag is false.
drafts = {p['slug'] for p in places if p['placeholder']}
for slug in drafts:
    (ROOT / 'stories' / f'{slug}.html').unlink(missing_ok=True)
places = [p for p in places if not p['placeholder']]
if drafts:
    print(f'Skipped {len(drafts)} placeholder places: {", ".join(sorted(drafts))}')
places.sort(key=lambda p: p['title'].casefold())
expected = {p['slug'] for p in places} | drafts
for page in (ROOT / 'stories').glob('*.html'):
    if page.stem not in expected:
        print(f'Warning: {page.relative_to(ROOT)} has no Markdown source; review before publishing.')
nav = ''.join(f'<a href="../{s}.html">{label}</a>' for s, label in [('research','Research'),('projects','Projects'),('writing','Writing'),('gallery','Field notes')])
for n, p in enumerate(places, 1):
    p['number'] = f'{n:02d}'
    p['x'], p['y'] = (p['lon'] + 180) / 360 * 100, (90 - p['lat']) / 180 * 100
    lat = f"{abs(p['lat']):.2f}° {'N' if p['lat'] >= 0 else 'S'}"
    lon = f"{abs(p['lon']):.2f}° {'E' if p['lon'] >= 0 else 'W'}"
    p['coordinates'] = f'{lat} / {lon}'
    body = render(p['body'])
    body = re.sub(r'((?:href|src)=")/(images|assets|videos)/', r'\1../\2/', body)
    title = esc(p['title'])
    label = 'PLACEHOLDER' if p['placeholder'] else 'FIELD NOTES'
    page = f'''<!doctype html><html lang="en"><head><script>try{{const t=localStorage.getItem('theme');if(t==='light'||t==='dark')document.documentElement.dataset.theme=t}}catch{{}}</script><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta name="color-scheme" content="light dark"><title>{title} — Javi around the world</title><link rel="stylesheet" href="../style.css"><script src="../script.js" defer></script></head><body><header class="header"><a class="wordmark" href="../index.html">Javier Chico Vázquez</a><nav aria-label="Main navigation">{nav}<a href="../teaching.html">Teaching</a><a href="../assets/cv-javier-chico.pdf">CV</a><a href="mailto:chicovazquez@maths.ox.ac.uk">Contact</a></nav><button class="theme-toggle" type="button" aria-label="Change colour theme"><span class="theme-icon" aria-hidden="true">◐</span><span class="theme-label">Theme</span></button></header><main class="wrap story-page"><a class="back-link" href="../gallery.html">← Back to the map</a><div class="story-intro"><p class="eyebrow">JAVI AROUND THE WORLD / {label}</p><h1>{title}<span>.</span></h1><p class="story-coordinates">{p['coordinates']}</p><p>{esc(p['description'])}</p></div><article class="article-body place-body">{body}</article><a class="back-link" href="../gallery.html">← Explore the map</a></main><footer class="footer wrap"><a class="wordmark" href="../index.html">Javier Chico Vázquez</a><div class="footer-right"><a href="../gallery.html">The map ↗</a><span>© <span data-year></span> Javier Chico Vázquez</span></div></footer></body></html>'''
    (ROOT / 'stories' / f"{p['slug']}.html").write_text(page, encoding='utf-8')
# Cluster close locations on this small world map. The card list provides every link.
groups = []
for p in places:
    # Merge every touching group, including groups bridged by this place.
    touching = [g for g in groups if any(abs(p['lat']-q['lat']) < 30 and min(abs(p['lon']-q['lon']), 360-abs(p['lon']-q['lon'])) < 35 for q in g)]
    merged = [p] + [q for g in touching for q in g]
    groups = [g for g in groups if not any(g is match for match in touching)]
    groups.append(sorted(merged, key=lambda q: q['title'].casefold()))
groups.sort(key=lambda g: g[0]['title'].casefold())
pins = []
group_links = []
map_panels = []
for group_index, group in enumerate(groups, 1):
    # Use an actual member's position, rather than an unvisited centroid at sea.
    marker = min(group, key=lambda p: sum((p['lat']-q['lat'])**2 + min(abs(p['lon']-q['lon']), 360-abs(p['lon']-q['lon']))**2 for q in group))
    x, y = marker['x'], marker['y']
    names = ', '.join(p['title'] for p in group)
    label = group[0]['number'] if len(group) == 1 else str(len(group)) + ' places'
    href = 'stories/' + group[0]['slug'] + '.html' if len(group) == 1 else f'#map-group-{group_index}'
    if len(group) > 1:
        links = ' · '.join(f'<a href="stories/{p["slug"]}.html">{esc(p["title"])}</a>' for p in group)
        group_links.append(f'<div class="map-group" id="map-group-{group_index}"><p class="eyebrow">{esc(names)}</p><p>{links}</p></div>')
        panel_links = ''.join(f'<li><a href="stories/{p["slug"]}.html">{esc(p["title"])} <span aria-hidden="true">↗</span></a></li>' for p in group)
        map_panels.append(f'<div class="map-panel" id="map-panel-{group_index}" hidden><div class="map-panel-heading"><strong>Choose a place</strong><button type="button" class="map-panel-close" aria-label="Close place list">×</button></div><ul>{panel_links}</ul></div>')
    controls = f' data-map-panel="map-panel-{group_index}" aria-controls="map-panel-{group_index}" aria-expanded="false"' if len(group) > 1 else ''
    pins.append(f'<a{controls} class="world-pin" style="--x:{x:.4f}%;--y:{y:.4f}%" href="{href}" aria-label="{esc(names, quote=True)}" title="{esc(names, quote=True)}"><span>{label}</span></a>')
cards = []
for p in places:
    graphic = f'<span class="story-graphic"><span>{p["coordinates"]}</span><span>↗</span></span>'
    if p['image']:
        if not (ROOT / p['image']).is_file() or not p['image_alt']:
            raise ValueError(f'{p["slug"]}: preview image must exist and have image_alt')
        graphic = f'<span class="story-graphic story-photo"><img src="{esc(p["image"], quote=True)}" alt="{esc(p["image_alt"], quote=True)}" loading="lazy"><span class="story-photo-coordinates">{p["coordinates"]}</span></span>'
        if p['image_credit']:
            graphic += f'<span class="story-photo-credit">{esc(p["image_credit"])}</span>'
    placeholder = '<span class="story-placeholder">Story coming soon</span>' if p['placeholder'] else ''
    cards.append(f'<a class="story-tile" id="place-{p["slug"]}" href="stories/{p["slug"]}.html">{graphic}<span class="story-title">{esc(p["title"])} <span>↗</span></span><span class="story-description">{esc(p["description"])}</span>{placeholder}</a>')
map_html = '<div class="world-frame"><div class="world-map" role="group" aria-label="World map of places"><img class="world-land" src="assets/world-land.svg" alt="" aria-hidden="true">' + ''.join(pins) + ''.join(map_panels) + '</div><div class="map-caption"><span>SELECT A PIN / NEARBY PLACES ARE GROUPED</span><span>WORLD MAP · NATURAL EARTH</span></div></div><div class="map-groups">' + ''.join(group_links) + '</div><div class="story-heading" id="places-list"><p class="eyebrow">THE STORIES</p><p>Choose a place to explore.</p></div><div class="story-grid">' + ''.join(cards) + '</div>'
def replace_between(path, start, end, content):
    text = path.read_text(encoding='utf-8')
    if text.count(start) != 1 or text.count(end) != 1:
        raise ValueError(f'{path}: expected one pair of markers')
    path.write_text(text.split(start)[0] + start + '\n' + content + '\n' + end + text.split(end)[1], encoding='utf-8')
replace_between(ROOT/'gallery.html', '<!-- PLACES START -->', '<!-- PLACES END -->', map_html)
teasers = ''.join(f'<i class="teaser-pin" style="--x:{p["x"]:.4f}%;--y:{p["y"]:.4f}%"></i>' for p in places)
replace_between(ROOT/'index.html', '<!-- PLACE TEASERS START -->', '<!-- PLACE TEASERS END -->', teasers)
print(f'Built {len(places)} place pages and {len(groups)} map markers.')
