"""Private pipes between the R data adapter and one standalone ML process per phase."""
import atexit
import os
from pathlib import Path
import pickle
import subprocess
import sys

_process = None
_replies = None


def _start_worker():
    global _process, _replies
    env = os.environ.copy()
    for name in ("PATH", "LD_LIBRARY_PATH", "LD_PRELOAD", "PYTHONPATH"):
        saved = env.get("EMS120_BERT_" + name)
        if saved:
            env[name] = saved
        elif saved == "":
            env.pop(name, None)
    python = env.get("RETICULATE_PYTHON") or sys.executable
    cmd = [python, "-u", "-X", "faulthandler", str(Path(__file__).with_name("bert_worker.py"))]
    # On Linux/WSL keep both normal log streams. Use stdout for replies on
    # native Windows, where pass_fds is unavailable.
    if os.name == "nt":
        _process = subprocess.Popen(cmd, env=env, stdin=subprocess.PIPE, stdout=subprocess.PIPE)
        _replies = _process.stdout
    else:
        read_fd, write_fd = os.pipe()
        try:
            _process = subprocess.Popen(cmd + [str(write_fd)], env=env,
                                        stdin=subprocess.PIPE, pass_fds=(write_fd,))
        except BaseException:
            os.close(read_fd)
            raise
        finally:
            os.close(write_fd)
        _replies = os.fdopen(read_fd, "rb")


def close_worker():
    global _process, _replies
    if _process is not None:
        try:
            _process.stdin.close()
            status = _process.wait()
            if status:
                raise RuntimeError(f"EMS120 model worker exited with status {status}; see its log")
        finally:
            _replies.close()
            _replies = _process = None


atexit.register(close_worker)


def call_ml(method, *args, **kwargs):
    if _process is None:
        _start_worker()
    try:
        pickle.dump((method, args, kwargs), _process.stdin, protocol=4)
        _process.stdin.flush()
        ok, result = pickle.load(_replies)
    except (EOFError, BrokenPipeError, ConnectionResetError) as exc:
        close_worker()
        raise RuntimeError(f"Model worker disconnected during {method}") from exc
    if not ok:
        raise RuntimeError(f"Model worker failed during {method}: {result}")
    return result
