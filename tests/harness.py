"""Runs elrio for a test, with a database and a store that are thrown away."""

import gzip
import json
import os
import pathlib
import shutil
import subprocess
import tempfile
import time
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent
ELRIO = os.environ.get("ELRIO", "elrio")


class Sandbox:
    """An empty elrio of its own, so that your runs and pipelines aren't touched."""

    def __init__(self):
        self.dir = pathlib.Path(tempfile.mkdtemp(prefix="pipelines-test-"))
        self.database = self._docker(
            "run", "--rm", "-d", "-e", "POSTGRES_PASSWORD=test", "-p", "127.0.0.1::5432", "postgres:17"
        )
        try:
            address = self._docker("port", self.database, "5432").splitlines()[0]
            self.url = f"postgres://postgres:test@{address}/postgres"
            self._wait_for_database()
        except BaseException:
            self.close()
            raise

    def _docker(self, *args):
        return subprocess.run(["docker", *args], check=True, stdout=subprocess.PIPE, text=True).stdout.strip()

    def _wait_for_database(self):
        # Over the network, because Postgres first starts once without it to set itself up.
        for _ in range(60):
            ready = ["docker", "exec", self.database, "pg_isready", "-h", "127.0.0.1"]
            if subprocess.run(ready, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0:
                return
            time.sleep(1)
        raise RuntimeError("the test's database didn't start within a minute")

    def close(self):
        subprocess.run(["docker", "rm", "-f", self.database], stdout=subprocess.DEVNULL)
        shutil.rmtree(self.dir, ignore_errors=True)

    def _env(self):
        # The settings of whoever runs the tests could point at a shared database or S3.
        env = {k: v for k, v in os.environ.items() if not k.startswith("ELRIO")}
        return {**env, "ELRIO_STORE": str(self.dir / "store"), "ELRIO_DB": self.url}

    def elrio(self, *args, check=True):
        """What elrio prints. With check, it must succeed."""
        out = subprocess.run(
            [ELRIO, *map(str, args)], env=self._env(), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
        )
        if check and out.returncode != 0:
            raise AssertionError(f"elrio {' '.join(map(str, args))}:\n{out.stdout[-3000:]}\n{out.stderr[-3000:]}")
        return out.stdout

    def run(self, *args, check=True):
        return json.loads(self.elrio("run", *args, "--json", check=check))

    def rows_from_folder(self, pipeline, folder):
        """What the web form gets when it builds a samplesheet from a folder."""
        serve = subprocess.Popen(
            [ELRIO, "serve", "--allow-launch", "--listen", "127.0.0.1:0"],
            env=self._env(), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        try:
            said = []
            for line in serve.stdout:
                said.append(line)
                if "listening on " in line:
                    break
            else:
                raise AssertionError("elrio serve didn't start:\n" + "".join(said))
            query = urllib.parse.urlencode({"pipeline": pipeline, "location": f"{folder}/"})
            address = f"{line.split('listening on ')[1].strip()}/api/v1/tables/from-folder?{query}"
            # Without the proxy that this computer may use for the internet.
            web = urllib.request.build_opener(urllib.request.ProxyHandler({}))
            with web.open(address, timeout=30) as answer:
                return json.load(answer)
        finally:
            serve.terminate()
            serve.wait(timeout=30)
            serve.stdout.close()

    def output(self, run, step, name):
        return self.elrio("cat", run["steps"][step]["outputs"][name])


def table(text):
    """A tab-separated table's rows, by their first column and then by column name."""
    head, *rows = (line.split("\t") for line in text.splitlines())
    return {row[0]: dict(zip(head, row)) for row in rows}


def read_gz(path):
    with gzip.open(path, "rt") as f:
        return f.read().splitlines()


def write_gz(path, lines):
    with gzip.open(path, "wt", compresslevel=1) as f:
        f.write("\n".join(lines) + "\n")
