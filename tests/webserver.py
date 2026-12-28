"""A static file server that behaves like S3: byte ranges, keep-alive, no listing. It can be slow, flaky or private."""
import os
import re
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer


class Server:
    def __init__(self, folder, delay=0.0):
        self.folder, self.delay = str(folder), delay
        self.log, self.fail_next, self.cut_next, self.token, self.ranges, self.lock = [], 0, 0, None, True, threading.Lock()
        self.region = None  # where the bucket is, when requests signed for another region are refused
        self.wrong_region = 400
        self.signed = []  # Authorization of every request
        outer = self

        class Handler(BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"
            disable_nagle_algorithm = True

            def log_message(self, *a):
                pass

            def answer(self, status, body=b"", **headers):
                self.send_response(status)
                for k, v in headers.items():
                    self.send_header(k.replace("_", "-"), v)
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)

            def do_GET(self):
                time.sleep(outer.delay)
                outer.signed.append(self.headers.get("Authorization", ""))
                path, _, query = self.path.partition("?")
                with outer.lock:
                    if outer.fail_next > 0:
                        outer.fail_next -= 1
                        return self.answer(503)
                    cut = outer.cut_next > 0
                    outer.cut_next -= cut
                if outer.token and outer.token not in (query, self.headers.get("Authorization", "")):
                    return self.answer(403)
                f = outer.folder + path
                if not os.path.isfile(f):
                    return self.answer(404)
                if outer.region and f"/{outer.region}/s3/" not in self.headers.get("Authorization", ""):
                    return self.answer(outer.wrong_region, x_amz_bucket_region=outer.region)
                size = os.path.getsize(f)
                m = re.fullmatch(r"bytes=(\d*)-(\d+)", self.headers.get("Range", ""))
                a, b = 0, size
                if m and outer.ranges:  # "bytes=-500" asks for the last 500
                    a, b = (int(m[1]), min(int(m[2]) + 1, size)) if m[1] else (max(0, size - int(m[2])), size)
                with open(f, "rb") as h:
                    h.seek(a)
                    body = h.read(b - a)
                with outer.lock:
                    outer.log.append((path, a, b - a))
                if cut:  # promise more than is sent, then hang up
                    self.send_response(206)
                    self.send_header("Content-Range", f"bytes {a}-{b - 1}/{size}")
                    self.send_header("Content-Length", str(len(body)))
                    self.end_headers()
                    self.wfile.write(body[: len(body) // 2])
                    self.close_connection = True
                    return
                if m and outer.ranges:
                    return self.answer(206, body, Content_Range=f"bytes {a}-{b - 1}/{size}")
                self.answer(200, body)

        class Web(ThreadingHTTPServer):
            daemon_threads, request_queue_size = True, 128  # the default queue of 5 drops connections opened together

        self.http = Web(("127.0.0.1", 0), Handler)
        self.url = f"http://127.0.0.1:{self.http.server_port}"
        threading.Thread(target=self.http.serve_forever, daemon=True).start()

    def bytes(self):
        return sum(n for _, _, n in self.log)

    def stop(self):
        self.http.shutdown()
        self.http.server_close()
