#!/usr/bin/env python3
"""Reads a file over HTTP, then from a server that stops answering."""
import http.server
import pathlib
import subprocess
import sys
import threading

data = pathlib.Path(sys.argv[2]).read_bytes()
done = threading.Event()


class Handler(http.server.BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def do_GET(self):
        first, last = self.headers['Range'].removeprefix('bytes=').split('-')
        first, last = int(first), min(int(last), len(data) - 1)
        self.send_response(206)
        self.send_header('Content-Range', f'bytes {first}-{last}/{len(data)}')
        self.send_header('Content-Length', str(last - first + 1))
        self.end_headers()
        if self.path == '/v10' and last - first == 7:
            self.wfile.write(b'HIC\0' + bytes([10, 0, 0, 0]))  # only the version probe is answered
        elif self.path == '/file':
            self.wfile.write(data[first:last + 1])
        else:
            self.wfile.write(data[first:first + 1])
            self.wfile.flush()
            done.wait(30)


server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), Handler)
server.daemon_threads = True
threading.Thread(target=server.serve_forever, daemon=True).start()
base = f'http://127.0.0.1:{server.server_port}'
try:
    subprocess.run([sys.argv[1], base + '/file', base + '/stalled', base + '/v10'], check=True, timeout=60)
finally:
    done.set()
    server.shutdown()
