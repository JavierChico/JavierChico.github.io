"""Render the maintained companion notes using the site's existing Markdown dependency."""
from pathlib import Path
import re
import mistune

HERE = Path(__file__).resolve().parent
source = (HERE / 'reading.md').read_text()
body = mistune.html(source)
body = re.sub(r'<h2>(.*?) \{#([\w-]+)\}</h2>', r'<h2 id="\2">\1</h2>', body)
body = re.sub(r'(<h2 id=)', r'</section><section>\1', body)
body = '<section>' + body + '</section>'
template = (HERE / 'index.html').read_text()
head = template.split('<main ')[0]
head = head.replace('Wind tunnel — Javier Chico Vázquez', 'Ideas behind the flow — Javier Chico Vázquez')
head = head.replace('  <script src="lbm-gl.js" defer></script>\n', '').replace('  <script src="app.js" defer></script>\n', '')
footer = template[template.index('<footer class="footer'):]
page = head + '<main class="wrap tunnel-page"><a class="back-link" href="index.html">← Back to the wind tunnel</a><article class="reading-article">' + body + '</article></main>\n' + footer
(HERE / 'read.html').write_text(page)
