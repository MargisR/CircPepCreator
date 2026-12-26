from functools import partial
from http.server import SimpleHTTPRequestHandler,ThreadingHTTPServer
from pathlib import Path
folder=Path(__file__).resolve().parents[1]/'frontend'
print('http://127.0.0.1:3010',flush=True)
ThreadingHTTPServer(('127.0.0.1',3010),partial(SimpleHTTPRequestHandler,directory=str(folder))).serve_forever()
