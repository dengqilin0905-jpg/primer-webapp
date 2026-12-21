"""Start the local Windows app and open the browser after its health check."""

import socket
import subprocess
import sys
from threading import Thread
import time
from urllib.error import URLError
from urllib.request import ProxyHandler, build_opener
import webbrowser


ADDRESS = "127.0.0.1"
PORT = 8501
URL = f"http://{ADDRESS}:{PORT}"


def open_when_ready(process):
    opener = build_opener(ProxyHandler({}))
    deadline = time.monotonic() + 60
    while process.poll() is None and time.monotonic() < deadline:
        try:
            with opener.open(URL + "/_stcore/health", timeout=1) as response:
                if response.read() == b"ok":
                    webbrowser.open(URL)
                    return
        except (URLError, TimeoutError):
            pass
        time.sleep(0.25)


def main():
    with socket.socket() as probe:
        if probe.connect_ex((ADDRESS, PORT)) == 0:
            print(f"Port {PORT} is occupied. Close the other local instance and retry.")
            return 1
    process = subprocess.Popen([
        sys.executable, "-B", "-m", "primer_webapp.launcher",
        "--server.address", ADDRESS, "--server.port", str(PORT),
        "--server.headless", "true", "--global.developmentMode", "false",
        "--browser.gatherUsageStats", "false",
    ])
    Thread(target=open_when_ready, args=(process,), daemon=True).start()
    try:
        return process.wait()
    except KeyboardInterrupt:
        return process.wait()


if __name__ == "__main__":
    raise SystemExit(main())
