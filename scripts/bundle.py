"""Inline frontend/ into one self-contained dist/index.html for offline use and static hosting."""
import base64,re,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=root/'frontend'
out=Path(sys.argv[1]) if len(sys.argv)>1 else root/'dist'/'index.html'
html=(src/'index.html').read_text(encoding='utf-8')
css=(src/'styles.css').read_text(encoding='utf-8')
js=(src/'app.js').read_text(encoding='utf-8')
mime={'.png':'image/png','.svg':'image/svg+xml','.webp':'image/webp'}
def image(m):
    path=src/m.group(1)
    return 'src="data:%s;base64,%s"'%(mime[path.suffix],base64.b64encode(path.read_bytes()).decode())
html=html.replace('<link rel="stylesheet" href="styles.css">','<style>\n'+css.rstrip('\n')+'</style>',1)
html=html.replace('<script src="app.js"></script>','<script>\n'+js+'</script>',1)
html=re.sub(r'src="(assets/[^"]+)"',image,html)
out.parent.mkdir(parents=True,exist_ok=True)
out.write_text(html,encoding='utf-8')
print(out)
