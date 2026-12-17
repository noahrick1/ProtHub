"""SSH connectivity for the Jobs tab, shared across every job kind (NAMD,
a generic container job, ...) rather than specific to any one of them: host
discovery via ~/.ssh/config, connect/push/submit, and remote environment-
module discovery (list + Lmod `spider` dependency-chain parsing) used to
build ClusterTargets.

Key-based auth only (private key / ssh-agent), no ProxyJump, host keys
auto-trusted on first connect after checking known_hosts/system host keys.
"""
from __future__ import annotations

import posixpath
import re
import shlex
import stat
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, List, Optional

try:
    import paramiko
    HAVE_PARAMIKO = True
except ImportError:
    paramiko = None  # type: ignore[assignment]
    HAVE_PARAMIKO = False


def have_ssh_backend() -> bool:
    return HAVE_PARAMIKO


@dataclass
class HostAlias:
    alias: str
    hostname: str
    user: str = ""
    port: int = 22
    identity_file: Optional[str] = None


def list_ssh_hosts(config_path: Path | None = None) -> List[HostAlias]:
    """Parse ~/.ssh/config (or config_path) via paramiko's SSHConfig. Skips
    wildcard-only aliases ('*', or anything containing '*'/'?'). [] if the
    backend or the config file is unavailable. Never raises."""
    if not HAVE_PARAMIKO:
        return []
    path = config_path or (Path.home() / ".ssh" / "config")
    if not path.exists():
        return []
    try:
        cfg = paramiko.config.SSHConfig()
        with open(path) as f:
            cfg.parse(f)
    except OSError:
        return []

    hosts: List[HostAlias] = []
    for alias in cfg.get_hostnames():
        if alias == "*" or "*" in alias or "?" in alias:
            continue
        try:
            resolved = cfg.lookup(alias)
        except Exception:
            continue
        identity_files = resolved.get("identityfile")
        hosts.append(HostAlias(
            alias=alias,
            hostname=resolved.get("hostname", alias),
            user=resolved.get("user", ""),
            port=int(resolved.get("port", 22)),
            identity_file=identity_files[0] if identity_files else None,
        ))
    return sorted(hosts, key=lambda h: h.alias)


@dataclass
class ConnectResult:
    ok: bool
    client: Optional["paramiko.SSHClient"] = None
    resolved: Optional[HostAlias] = None
    error: str = ""


def connect(alias: str, config_path: Path | None = None, timeout: float = 15.0,
            identity_file: str = "") -> ConnectResult:
    """Key-based auth only, no ProxyJump. Loads system host keys + known_hosts
    first so already-known hosts still verify normally; only genuinely new
    hosts get silently trusted (AutoAddPolicy). `identity_file`, when set,
    overrides whatever ~/.ssh/config would otherwise resolve for this host
    (some clusters need a key ssh-config doesn't already cover). Never raises."""
    if not HAVE_PARAMIKO:
        return ConnectResult(False, error="paramiko is not installed.")

    resolved = next((h for h in list_ssh_hosts(config_path) if h.alias == alias), None)
    if resolved is None:
        resolved = HostAlias(alias=alias, hostname=alias)  # treat the alias itself as a hostname

    try:
        client = paramiko.SSHClient()
        client.load_system_host_keys()
        known_hosts = Path.home() / ".ssh" / "known_hosts"
        if known_hosts.exists():
            client.load_host_keys(str(known_hosts))
        client.set_missing_host_key_policy(paramiko.AutoAddPolicy())

        kwargs = {"hostname": resolved.hostname, "port": resolved.port, "timeout": timeout}
        if resolved.user:
            kwargs["username"] = resolved.user
        key_filename = identity_file or resolved.identity_file
        if key_filename:
            kwargs["key_filename"] = key_filename
        client.connect(**kwargs)
    except Exception as exc:
        return ConnectResult(False, resolved=resolved, error=str(exc))

    return ConnectResult(True, client=client, resolved=resolved)


def close(client) -> None:
    try:
        client.close()
    except Exception:
        pass


def remote_dir_exists(client, remote_dir: str) -> bool:
    try:
        sftp = client.open_sftp()
        try:
            sftp.stat(remote_dir)
            return True
        except IOError:
            return False
        finally:
            sftp.close()
    except Exception:
        return False


def make_remote_dir(sftp, remote_dir: str) -> None:
    """Create remote_dir and any missing parents (absolute POSIX path)."""
    if not remote_dir or remote_dir == "/":
        return
    cur = ""
    for part in remote_dir.strip("/").split("/"):
        cur += "/" + part
        try:
            sftp.stat(cur)
        except IOError:
            sftp.mkdir(cur)


@dataclass
class EnsureDirResult:
    ok: bool
    created: bool = False     # the folder did not exist and was made now
    error: str = ""


def ensure_remote_dir(client, remote_dir: str) -> EnsureDirResult:
    """Check whether `remote_dir` exists on the resource and create it (with any missing parents) if
    it does not. Never raises."""
    try:
        sftp = client.open_sftp()
    except Exception as exc:
        return EnsureDirResult(False, error=str(exc))
    try:
        try:
            sftp.stat(remote_dir)
            return EnsureDirResult(True, created=False)
        except IOError:
            pass
        make_remote_dir(sftp, remote_dir)
        return EnsureDirResult(True, created=True)
    except Exception as exc:
        return EnsureDirResult(False, error=str(exc))
    finally:
        sftp.close()


@dataclass
class PushResult:
    ok: bool
    n_files: int = 0
    n_bytes: int = 0
    remote_dir: str = ""
    error: str = ""


def push_directory(client, local_dir: Path, remote_dir: str,
                    progress: Optional[Callable[[int, int], None]] = None) -> PushResult:
    """Recursively upload local_dir's contents into remote_dir (an absolute
    POSIX path). Never raises.

    sftp.put() copies file *content* only — it does not preserve Unix
    permission bits, so without an explicit chmod every uploaded file lands
    with whatever the server's default create-mode/umask gives it (commonly
    not executable). That would leave the generated workflow/cluster .sh
    scripts (chmod'd executable locally by hpc_engine.stage_project())
    non-executable once pushed, so each file's local mode is restored
    remotely here.
    """
    try:
        sftp = client.open_sftp()
    except Exception as exc:
        return PushResult(False, error=str(exc))

    try:
        files = sorted(p for p in local_dir.rglob("*") if p.is_file())
        total = len(files)
        n_bytes = 0
        make_remote_dir(sftp, remote_dir)
        for i, f in enumerate(files):
            rel = f.relative_to(local_dir).as_posix()
            remote_path = posixpath.join(remote_dir, rel)
            make_remote_dir(sftp, posixpath.dirname(remote_path))
            sftp.put(str(f), remote_path)
            sftp.chmod(remote_path, stat.S_IMODE(f.stat().st_mode))
            n_bytes += f.stat().st_size
            if progress:
                progress(i + 1, total)
        return PushResult(True, n_files=total, n_bytes=n_bytes, remote_dir=remote_dir)
    except Exception as exc:
        return PushResult(False, error=str(exc))
    finally:
        sftp.close()


@dataclass
class RemoteEntry:
    name: str
    is_dir: bool
    size: int = 0


@dataclass
class ListDirResult:
    ok: bool
    path: str = ""
    entries: List[RemoteEntry] = field(default_factory=list)
    error: str = ""


def list_remote_dir(client, remote_dir: str = "") -> ListDirResult:
    """List one directory's immediate children over SFTP (not recursive) for
    a remote-folder-browser dialog. An empty remote_dir resolves to the SFTP
    session's default (usually $HOME) via normalize(), so the browser always
    has a concrete starting path. Dirs sorted before files, alphabetical
    within each group. Never raises."""
    try:
        sftp = client.open_sftp()
    except Exception as exc:
        return ListDirResult(False, error=str(exc))
    try:
        path = remote_dir or sftp.normalize(".")
        entries = []
        for attr in sftp.listdir_attr(path):
            entries.append(RemoteEntry(
                name=attr.filename,
                is_dir=stat.S_ISDIR(attr.st_mode or 0),
                size=attr.st_size or 0,
            ))
        entries.sort(key=lambda e: (not e.is_dir, e.name.lower()))
        return ListDirResult(True, path=path, entries=entries)
    except Exception as exc:
        return ListDirResult(False, path=remote_dir, error=str(exc))
    finally:
        sftp.close()


def _sftp_walk_files(sftp, remote_dir: str) -> List[str]:
    """Recursively list every file's absolute path under remote_dir."""
    files: List[str] = []
    for attr in sftp.listdir_attr(remote_dir):
        remote_path = posixpath.join(remote_dir, attr.filename)
        if stat.S_ISDIR(attr.st_mode or 0):
            files.extend(_sftp_walk_files(sftp, remote_path))
        else:
            files.append(remote_path)
    return files


@dataclass
class PullResult:
    ok: bool
    n_files: int = 0
    n_bytes: int = 0
    local_dir: Optional[Path] = None
    error: str = ""


def pull_directory(client, remote_dir: str, local_dir: Path,
                    progress: Optional[Callable[[int, int], None]] = None) -> PullResult:
    """Recursively download remote_dir's contents into local_dir (an absolute
    POSIX remote path -> a local Path). The download counterpart to
    push_directory(). Never raises."""
    try:
        sftp = client.open_sftp()
    except Exception as exc:
        return PullResult(False, error=str(exc))

    try:
        files = sorted(_sftp_walk_files(sftp, remote_dir))
        total = len(files)
        n_bytes = 0
        for i, remote_path in enumerate(files):
            rel = posixpath.relpath(remote_path, remote_dir)
            local_path = local_dir / rel
            local_path.parent.mkdir(parents=True, exist_ok=True)
            sftp.get(remote_path, str(local_path))
            n_bytes += local_path.stat().st_size
            if progress:
                progress(i + 1, total)
        return PullResult(True, n_files=total, n_bytes=n_bytes, local_dir=local_dir)
    except Exception as exc:
        return PullResult(False, error=str(exc))
    finally:
        sftp.close()


def write_remote_text(client, remote_path: str, text: str) -> bool:
    """Minimal SFTP write, used e.g. to drop a small marker file (a
    submitted job's id) into a simulation's remote folder so a later
    directory *scan* can recover it without a separate local registry.
    Never raises — False on any failure."""
    try:
        sftp = client.open_sftp()
        try:
            with sftp.open(remote_path, "w") as f:
                f.write(text)
            return True
        finally:
            sftp.close()
    except Exception:
        return False


def read_remote_text(client, remote_path: str) -> Optional[str]:
    """The read side of write_remote_text. None if the file doesn't exist
    or can't be read (an older/foreign folder, or one that was staged but
    never actually submitted). Never raises."""
    try:
        sftp = client.open_sftp()
        try:
            with sftp.open(remote_path, "r") as f:
                return f.read().decode(errors="replace")
        finally:
            sftp.close()
    except Exception:
        return None


@dataclass
class DeleteResult:
    ok: bool
    error: str = ""


def delete_remote_dir(client, remote_dir: str) -> DeleteResult:
    """`rm -rf <remote_dir>` over SSH, checked via the real exit status (not
    text-scraping like most of this module's other best-effort parsers —
    this one is destructive, so "did it actually succeed" must be exact).
    Refuses an empty or root path outright as a last-ditch guard beneath
    whatever confirmation the UI already asked for. Never raises."""
    if not remote_dir or remote_dir.strip("/") == "":
        return DeleteResult(False, error="Refusing to delete an empty or root path.")
    cmd = f"rm -rf {shlex.quote(remote_dir)}"
    try:
        _, stdout, stderr = client.exec_command(cmd)
        code = stdout.channel.recv_exit_status()
        err = stderr.read().decode(errors="replace")
    except Exception as exc:
        return DeleteResult(False, error=str(exc))
    if code == 0:
        return DeleteResult(True)
    return DeleteResult(False, error=err.strip() or f"rm exited with code {code}")


@dataclass
class SubmitResult:
    ok: bool
    job_id: str = ""
    stdout: str = ""
    stderr: str = ""
    error: str = ""


def submit_job(client, remote_dir: str, cluster_script: str, workflow_script: str) -> SubmitResult:
    cmd = (f"cd {shlex.quote(remote_dir)} && "
           f"sbatch {shlex.quote(cluster_script)} {shlex.quote(workflow_script)}")
    try:
        _, stdout, stderr = client.exec_command(cmd)
        out = stdout.read().decode(errors="replace")
        err = stderr.read().decode(errors="replace")
    except Exception as exc:
        return SubmitResult(False, error=str(exc))

    match = re.search(r"Submitted batch job (\d+)", out)
    if match:
        return SubmitResult(True, job_id=match.group(1), stdout=out, stderr=err)
    return SubmitResult(False, stdout=out, stderr=err,
                         error=err.strip() or out.strip() or "sbatch did not report a job id")


_TERMINAL_JOB_STATES = frozenset({
    "COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY",
    "NODE_FAIL", "PREEMPTED", "BOOT_FAIL", "DEADLINE", "UNKNOWN",
})


@dataclass
class JobStatusResult:
    ok: bool
    job_id: str = ""
    state: str = ""
    raw_output: str = ""
    error: str = ""

    @property
    def is_terminal(self) -> bool:
        return self.state.upper() in _TERMINAL_JOB_STATES


def job_status(client, job_id: str) -> JobStatusResult:
    """`squeue` first (covers PENDING/RUNNING while still scheduler-visible);
    if the job has aged out of squeue, fall back to `sacct` for its terminal
    state. Best-effort text scraping like list_available_modules/
    spider_module — no stable machine-readable API across Slurm versions.
    Never raises.

    Stderr is discarded (not merged via ``2>&1``) on both commands: once a
    job ages out of squeue's live-queue view (normal shortly after it
    finishes), squeue writes an error like "slurm_load_jobs error: Invalid
    job id specified" to stderr and nothing to stdout — merging it in would
    make that error text look like a real, non-empty state and skip the
    sacct fallback entirely instead of falling through to it.
    """
    try:
        cmd = f"squeue -j {shlex.quote(job_id)} -h -o %T 2>/dev/null"
        _, stdout, _ = client.exec_command(cmd)
        out = stdout.read().decode(errors="replace").strip()
    except Exception as exc:
        return JobStatusResult(False, job_id=job_id, error=str(exc))

    if out:
        return JobStatusResult(True, job_id=job_id, state=out.splitlines()[0].strip(), raw_output=out)

    try:
        cmd2 = f"sacct -j {shlex.quote(job_id)} -n -o State --parsable2 2>/dev/null"
        _, stdout2, _ = client.exec_command(cmd2)
        out2 = stdout2.read().decode(errors="replace").strip()
    except Exception as exc:
        return JobStatusResult(False, job_id=job_id, error=str(exc))

    state = out2.splitlines()[0].strip() if out2 else "UNKNOWN"
    return JobStatusResult(True, job_id=job_id, state=state, raw_output=out2)


def list_available_modules(client) -> List[str]:
    """`module avail` in terse mode, parsed into a flat sorted list of module
    names (e.g. "namd/3.0.1-smp"). Best-effort text scraping — module systems
    have no stable machine-readable API. [] on any failure. Never raises."""
    try:
        _, stdout, _ = client.exec_command("bash -lc 'module -t avail' 2>&1")
        out = stdout.read().decode(errors="replace")
    except Exception:
        return []

    names = set()
    for line in out.splitlines():
        line = line.strip()
        if not line or line.startswith("---") or line.endswith(":"):
            continue
        token = line.split()[0]
        token = re.sub(r"\([^)]*\)$", "", token).rstrip("*+").strip()
        if token:
            names.add(token)
    return sorted(names)


@dataclass
class PartitionsResult:
    ok: bool
    partitions: List[str] = field(default_factory=list)
    default: str = ""
    error: str = ""


def list_partitions(client) -> PartitionsResult:
    """`sinfo -h -o %P`, parsed into partition names. Slurm marks the
    default partition with a trailing '*' — stripped, but recorded
    separately (as `default`) so the UI can pre-select it. Best-effort text
    scraping like list_available_modules/spider_module — no stable
    machine-readable API guaranteed across Slurm versions. Never raises."""
    try:
        _, stdout, _ = client.exec_command("sinfo -h -o %P 2>&1")
        out = stdout.read().decode(errors="replace")
    except Exception as exc:
        return PartitionsResult(False, error=str(exc))

    names: List[str] = []
    default = ""
    for line in out.splitlines():
        name = line.strip()
        if not name:
            continue
        if name.endswith("*"):
            name = name[:-1]
            default = name
        if name not in names:
            names.append(name)
    return PartitionsResult(True, partitions=sorted(names), default=default)


@dataclass
class SpiderResult:
    ok: bool
    module: str = ""
    load_order: List[str] = field(default_factory=list)
    raw_output: str = ""
    error: str = ""


def _parse_spider_prerequisites(text: str, module_name: str) -> List[str]:
    """Best-effort parse of Lmod's `module spider <name>` prerequisite block:
        You will need to load all module(s) on any one of the lines below
        before the "namd/3.0.1-smp" module is available to load:
          gcc/11.5.0  openmpi/4.1.7
    Returns prerequisites + [module_name] (first alternative line if several
    are offered), or just [module_name] if no such block is found (no
    prerequisites, or a module system — e.g. environment-modules — that
    doesn't support `spider`)."""
    lines = text.splitlines()
    header_idx = next(
        (i for i, line in enumerate(lines)
         if "module(s)" in line and "before" in line and module_name in line),
        None,
    )
    if header_idx is None:
        return [module_name]
    for line in lines[header_idx + 1:]:
        stripped = line.strip()
        if stripped:
            return stripped.split() + [module_name]
    return [module_name]


def spider_module(client, module_name: str) -> SpiderResult:
    """Runs `module spider <module_name>` remotely and parses its prerequisite
    chain (see _parse_spider_prerequisites). Inherently best-effort — the UI
    must show `load_order` to the user as an editable list before it's saved
    into a ClusterTarget, never apply it silently. Never raises."""
    try:
        cmd = f"bash -lc 'module spider {shlex.quote(module_name)}' 2>&1"
        _, stdout, _ = client.exec_command(cmd)
        out = stdout.read().decode(errors="replace")
    except Exception as exc:
        return SpiderResult(False, module=module_name, error=str(exc))

    load_order = _parse_spider_prerequisites(out, module_name)
    return SpiderResult(True, module=module_name, load_order=load_order, raw_output=out)


@dataclass
class SpiderSearchResult:
    ok: bool
    term: str = ""
    modules: List[str] = field(default_factory=list)
    error: str = ""


def _parse_spider_search(text: str, term: str) -> List[str]:
    """Best-effort parse of a bare (no-version) `module spider <term>`
    search, used to find a module that's hierarchically hidden from `module
    avail` (Lmod only lists a module once its prerequisites — e.g. a
    compiler/MPI toolchain — are already loaded, so a fresh session's
    `module avail` can miss NAMD entirely even though it exists). Two shapes
    Lmod produces, depending on how many versions match:

    Multiple versions -> an explicit block:
        Versions:
            namd/2.14
            namd/3.0.1-smp

    Exactly one version -> the section header names it directly:
        namd: namd/3.0.1-smp
    """
    lines = text.splitlines()
    start = next((i for i, line in enumerate(lines) if line.strip() == "Versions:"), None)
    if start is not None:
        names = []
        for line in lines[start + 1:]:
            stripped = line.strip()
            if not stripped:
                break
            names.append(stripped)
        return names

    for line in lines:
        stripped = line.strip()
        if stripped.lower().startswith(term.lower() + ":"):
            name = stripped.split(":", 1)[1].strip()
            if name:
                return [name]
    return []


def spider_search(client, term: str) -> SpiderSearchResult:
    """`module spider <term>` with a bare search term (no version) — searches
    the whole module tree unconditionally, unlike `module avail`/
    list_available_modules which only shows what's visible given whatever is
    currently loaded. Use this as a fallback when a module you expect (e.g.
    NAMD) doesn't turn up in list_available_modules. Best-effort text
    scraping, same conventions as spider_module. Never raises."""
    try:
        cmd = f"bash -lc 'module spider {shlex.quote(term)}' 2>&1"
        _, stdout, _ = client.exec_command(cmd)
        out = stdout.read().decode(errors="replace")
    except Exception as exc:
        return SpiderSearchResult(False, term=term, error=str(exc))

    return SpiderSearchResult(True, term=term, modules=_parse_spider_search(out, term))
