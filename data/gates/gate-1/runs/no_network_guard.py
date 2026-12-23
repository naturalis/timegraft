"""A proxy that lets nothing through and records every attempt (Gate 1, metric 1, #147).

    python no_network_guard.py PORTFILE LOG

Listens on a free port of 127.0.0.1, writes the port to PORTFILE, and answers every request with 403 after
appending its first line (``CONNECT api.timetree.org:443 HTTP/1.1``, ``GET http://...``) to LOG. With
HTTPS_PROXY and HTTP_PROXY pointed at it and NO_PROXY unset, every request that urllib makes (the only way
the frozen commit and the legacy commit e20fdf6 reach TimeTree and ChecklistBank, ``timegraft.webapi``) fails
and leaves a line in LOG, so a non-empty LOG means the run asked a question its cache could not answer.
"""

import socket
import sys
import threading


def serve(portfile, log):
    srv = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    srv.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    srv.bind(("127.0.0.1", 0))
    srv.listen(64)
    lock = threading.Lock()

    def handle(conn):
        with conn:
            conn.settimeout(10)
            try:
                first = conn.recv(4096).split(b"\r\n", 1)[0].decode(errors="replace")
            except OSError:
                first = "(no request line)"
            with lock, open(log, "a") as fh:
                fh.write(first + "\n")
            try:
                conn.sendall(b"HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\nConnection: close\r\n\r\n")
            except OSError:
                pass

    with open(portfile, "w") as fh:
        fh.write(str(srv.getsockname()[1]))
    while True:
        conn, _ = srv.accept()
        threading.Thread(target=handle, args=(conn,), daemon=True).start()


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    serve(sys.argv[1], sys.argv[2])
