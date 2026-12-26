import json
import errno
import tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
import prepare_progress as io


def main():
    with tempfile.TemporaryDirectory() as tmp:
        source, target = Path(tmp)/"source", Path(tmp)/"target"
        source.write_bytes(b"durable dosage")
        identity = io._stamp(source)
        replace = io.os.replace
        def transient(src, dst):
            if transient.first:
                transient.first = False
                raise FileNotFoundError(errno.ENOENT, "transient metadata failure")
            replace(src, dst)
        transient.first = True
        with patch.object(io.os, "replace", transient), patch.object(io.time, "sleep"):
            io._publish(source, target, identity)
        assert target.read_bytes() == b"durable dosage"
        source.write_bytes(b"second tile")
        identity = io._stamp(source)
        def completed(src, dst):
            replace(src, dst)
            raise FileNotFoundError(errno.ENOENT, "lost rename reply")
        with patch.object(io.os, "replace", completed):
            io._publish(source, target, identity)
        assert target.read_bytes() == b"second tile"
        with patch.object(io.time, "sleep"):
            try:
                io._publish(source, target, [-1, -1, 0, 0])
            except FileNotFoundError:
                pass
            else:
                raise AssertionError("Missing source accepted")
    expected = (np.arange(35).reshape(5, 7) % 4 - 1).astype(np.float16)
    def blocks(start):
        for col in range(start, 7, 2):
            yield expected[:, col:col+2].T
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        original = io.atomic_json
        def fail(path_or_state, state_or_path):
            # core2 atomic_json takes (state, path).
            state, path = path_or_state, state_or_path
            original(state, path)
            if state.get("rows_completed") == 2:
                raise RuntimeError("assembly interruption")
        with patch.object(io, "ASSEMBLY_BYTES", 28), patch.object(io, "atomic_json", fail):
            try:
                io.write_staged_matrix(root, "s", (5,7), blocks, commit_columns=3)
            except RuntimeError as e:
                assert str(e) == "assembly interruption"
            else:
                raise AssertionError("Expected interruption")
        state = json.loads((root/"dosage-progress.json").read_text())
        assert state["columns_completed"] == 7 and state["rows_completed"] == 2
        def no_decode(start):
            raise AssertionError("Completed tiles must not be decoded twice")
        with patch.object(io, "ASSEMBLY_BYTES", 28):
            result = io.write_staged_matrix(root,"s",(5,7),no_decode,commit_columns=3)
        np.testing.assert_array_equal(np.load(result),expected)
        assert np.load(result).flags.c_contiguous and not (root/"dosage-tiles").exists()
        assert io.write_staged_matrix(root,"s",(5,7),no_decode,commit_columns=3)==result
        try:
            io.write_staged_matrix(root,"changed",(5,7),blocks,commit_columns=3)
        except ValueError:
            pass
        else:
            raise AssertionError("Input mismatch accepted")
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        def broken(start):
            yield expected[:,:3].T
            raise RuntimeError("decode interruption")
        try:
            io.write_staged_matrix(root,"s",(5,7),broken,commit_columns=3)
        except RuntimeError:
            pass
        tile=next((root/"dosage-tiles").glob("*.npy"))
        with tile.open("ab") as f: f.write(b"corrupt")
        try:
            io.write_staged_matrix(root,"s",(5,7),blocks,commit_columns=3)
        except ValueError as e:
            assert "tile changed" in str(e)
        else:
            raise AssertionError("Changed tile accepted")
    print("PASS: interrupted assembly resume, no re-decode, C order, source mismatch and tile corruption rejection")

if __name__ == "__main__": main()
