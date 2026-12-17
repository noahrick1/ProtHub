"""Qt-free tests for the Simulation Setup HPC feature: workflow-script
generation, validation, cluster-target script generation + persistence, and
end-to-end local staging. Network/SSH-dependent pieces are added incrementally
in later milestones and always guard with a SKIP: message when unavailable.
"""
from __future__ import annotations

import os

# These tests exercise the container-backed NAMD run path, i.e. a user who built
# their own NAMD image (see namd_jobkind.image_configured).
os.environ.setdefault("PROTHUB_NAMD_IMAGE", "ghcr.io/example/namd:test")
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path

from prothub.core import boltz2_jobkind as B2
from prothub.core import container_jobkind as CJ
from prothub.core import gromacs_jobkind as GJ
from prothub.core import hpc as HPC
from prothub.core import hpc_cluster as HC
from prothub.core import hpc_engine as HE
from prothub.core import hpc_jobkind as JK
from prothub.core import hpc_local as HL
from prothub.core import hpc_workflow as HW
from prothub.core import image_pull as IP
from prothub.core import job_status as JS
from prothub.core import namd_jobkind as NJ
from prothub.core import sim_log as SL
from prothub.core.hpc_project import JobProject, StageSpec, validate_project


class _FakeChannel:
    """Stands in for paramiko's Channel.recv_exit_status()."""
    def __init__(self, exit_code: int):
        self._exit_code = exit_code

    def recv_exit_status(self):
        return self._exit_code


class _FakeStream:
    """Stands in for paramiko's stdout/stderr channel-file objects."""
    def __init__(self, text: str, exit_code: int = 0):
        self._data = text.encode()
        self.channel = _FakeChannel(exit_code)

    def read(self):
        return self._data


class _FakeClient:
    """Stands in for paramiko.SSHClient for exec_command-only tests — no
    network, no real SSH involved."""
    def __init__(self, responses: dict):
        # cmd-substring -> stdout text, or (stdout, exit_code), or
        # (stdout, exit_code, stderr) — for tests that check the real exit
        # status (delete_remote_dir) rather than just text-scraping.
        self._responses = responses
        self.commands: list = []     # every command sent, in order

    def exec_command(self, cmd):
        self.commands.append(cmd)
        for key, value in self._responses.items():
            if key in cmd:
                if isinstance(value, tuple):
                    out = value[0]
                    code = value[1] if len(value) > 1 else 0
                    err = value[2] if len(value) > 2 else ""
                else:
                    out, code, err = value, 0, ""
                return None, _FakeStream(out, code), _FakeStream(err)
        return None, _FakeStream(""), _FakeStream("")


class _FakeSFTPAttr:
    """Stands in for paramiko.SFTPAttributes — derived from a real local
    os.stat() so st_mode's directory bit is genuine, not hand-faked."""
    def __init__(self, path: Path):
        st = path.stat()
        self.filename = path.name
        self.st_mode = st.st_mode
        self.st_size = st.st_size


class _FakeSFTP:
    """Stands in for paramiko's SFTPClient, backed by a real local directory
    standing in for the remote filesystem's "/" — no network, no paramiko,
    but exercises the exact stat/mkdir/listdir_attr/put/get calls
    push_directory/pull_directory/list_remote_dir/make_remote_dir make."""
    def __init__(self, root: Path):
        self.root = root
        self.chmod_calls = []  # [(remote_path, mode)] — for permission-preservation tests

    def _resolve(self, remote_path: str) -> Path:
        return self.root / remote_path.lstrip("/")

    def stat(self, remote_path: str):
        p = self._resolve(remote_path)
        if not p.exists():
            raise IOError(f"No such file: {remote_path}")
        return _FakeSFTPAttr(p)

    def mkdir(self, remote_path: str) -> None:
        self._resolve(remote_path).mkdir()

    def listdir_attr(self, remote_path: str):
        return [_FakeSFTPAttr(child) for child in sorted(self._resolve(remote_path).iterdir())]

    def put(self, local_path: str, remote_path: str) -> None:
        shutil.copy2(local_path, self._resolve(remote_path))

    def chmod(self, remote_path: str, mode: int) -> None:
        self.chmod_calls.append((remote_path, mode))
        os.chmod(self._resolve(remote_path), mode)

    def get(self, remote_path: str, local_path: str) -> None:
        shutil.copy2(self._resolve(remote_path), local_path)

    def open(self, remote_path: str, mode: str = "r"):
        return _FakeSFTPFile(self._resolve(remote_path), mode)

    def normalize(self, path: str) -> str:
        return "/"

    def close(self) -> None:
        pass


class _FakeSFTPFile:
    """Stands in for paramiko.SFTPFile — always binary underneath (real
    paramiko is byte-oriented regardless of the mode string), auto-encoding
    a str passed to write() the same way real paramiko does, so
    write_remote_text/read_remote_text exercise the exact same str<->bytes
    boundary they do against a real connection."""
    def __init__(self, path: Path, mode: str):
        self._f = open(path, "wb" if "w" in mode else "rb")

    def write(self, data) -> None:
        if isinstance(data, str):
            data = data.encode("utf-8")
        self._f.write(data)

    def read(self):
        return self._f.read()

    def __enter__(self):
        return self

    def __exit__(self, *exc) -> None:
        self._f.close()


class _FakeSFTPClient:
    """Stands in for paramiko.SSHClient for open_sftp()-only tests."""
    def __init__(self, root: Path):
        self._root = root

    def open_sftp(self):
        return _FakeSFTP(self._root)


class _FakeSSHClient(_FakeClient):
    """_FakeClient's exec_command dict-response behavior plus open_sftp()
    backed by a local directory (_FakeSFTP) on one object -- image_pull.py's
    remote_submit/remote_status need both (push_directory + submit_job, then
    job_status + read_remote_text), unlike every single-concern fake above."""
    def __init__(self, root: Path, responses: dict):
        super().__init__(responses)
        self._root = root

    def open_sftp(self):
        return _FakeSFTP(self._root)


def _tmp_project(root: Path) -> JobProject:
    root.mkdir(parents=True, exist_ok=True)
    psf = root / "system.psf"
    pdb = root / "system.pdb"
    psf.write_text("PSF\n")
    pdb.write_text("CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1\n")
    prm = root / "par_test.prm"
    prm.write_text("* test parameter file\n")

    return JobProject(
        simname="test_equi",
        psf_path=psf,
        pdb_path=pdb,
        parameter_files=[prm],
        box_dims=(80.0, 80.0, 90.0),
        general_overrides={
            "GENERAL_timestep": "2",
            "GENERAL_pbc": '"on"',
        },
        stages=[
            StageSpec(kind="minimize", inputtype="NONE", numsteps=500000),
            StageSpec(kind="NPT", inputtype="coordsandpbc", numsteps=15000000),
        ],
        cluster_target="test-cluster",
    )


def test_box_dims_from_universe() -> None:
    """Regression test for a real bug: an already-solvated structure's
    bounding box was getting the bare-solute padding heuristic added on top
    of it a second time (a real 67x63x74 A water box was reported as
    ~87x83x94 A). Bulk water already IS the intended box size, so it must be
    reported as-is; a bare solute (no bulk water) still gets padded."""
    import numpy as np
    import MDAnalysis as mda

    n = 5
    u = mda.Universe.empty(n, n_residues=n, atom_resindex=list(range(n)), trajectory=True)
    u.add_TopologyAttr("names", ["CA"] * n)
    u.add_TopologyAttr("resnames", ["ALA"] * n)
    u.add_TopologyAttr("resids", list(range(1, n + 1)))
    u.atoms.positions = [[0, 0, 0], [10, 0, 0], [0, 10, 0], [0, 0, 10], [5, 5, 5]]
    dims = HW.box_dims_from_universe(u, padding=10.0)
    assert dims == (30.0, 30.0, 30.0), (
        "bare solute (no bulk water) must still get the padding heuristic", dims)

    # already-solvated: a bulk-water shell whose own extent already is the
    # intended box size (two corner atoms pin the extent to a known value).
    n_waters = 600  # 1800 atoms, comfortably above _BULK_WATER_ATOMS
    rng = np.random.default_rng(0)
    water_pos = rng.uniform(0, 60, size=(n_waters * 3, 3))
    water_pos[0] = [0.0, 0.0, 0.0]
    water_pos[1] = [67.5, 63.0, 73.7]
    n2 = n + n_waters * 3
    resindex = list(range(n)) + [n + i // 3 for i in range(n_waters * 3)]
    u2 = mda.Universe.empty(n2, n_residues=n + n_waters, atom_resindex=resindex, trajectory=True)
    u2.add_TopologyAttr("names", ["CA"] * n + ["OH2", "H1", "H2"] * n_waters)
    u2.add_TopologyAttr("resnames", ["ALA"] * n + ["TIP3"] * n_waters)
    u2.add_TopologyAttr("resids", list(range(1, n + 1)) + list(range(1, n_waters + 1)))
    u2.atoms.positions = np.vstack([u.atoms.positions, water_pos])
    dims2 = HW.box_dims_from_universe(u2, padding=10.0)
    for d, e in zip(dims2, (67.5, 63.0, 73.7)):
        assert abs(d - e) < 1e-3, (
            "already-solvated structure must report its own bounding box, "
            "not extent+padding stacked on top of it", dims2)
    print(f"box_dims_from_universe OK (bare solute padded to {dims}; "
          f"already-solvated system reported as-is {tuple(round(x, 1) for x in dims2)}, "
          "no double-padding)")


def test_workflow_generation() -> None:
    with tempfile.TemporaryDirectory() as td:
        project = _tmp_project(Path(td))
        res = HW.generate_workflow_script(project)
        assert res.ok, res.error
        text = res.script_text

        assert "simname=test_equi" in text
        assert 'inputfiles="../../input/system"' in text
        # the engine's own default_settings() sets these from $inputfiles
        # before this script is even sourced (so before $inputfiles has a
        # real value) -- must be re-set here, after $inputfiles is defined,
        # or every FEP stage's alchFile resolves to the empty-stem ".pdb".
        inputfiles_idx = text.index('inputfiles="../../input/system"')
        fep_pdb_idx = text.index('FEP_pdb="${inputfiles}.pdb"')
        assert inputfiles_idx < fep_pdb_idx
        assert 'FEP_psf="${inputfiles}.psf"' in text
        assert 'FEP_alchfile="${inputfiles}.pdb"' in text
        assert "xpbc=80" in text and "ypbc=80" in text and "zpbc=90" in text
        assert "GENERAL_timestep=2" in text
        assert 'GENERAL_pbc="on"' in text
        assert "simproc () {" in text

        # Stages appear in order, with correctly zero-padded, position-derived numbers.
        min_idx = text.index('minimize "01" "NONE" 500000')
        npt_idx = text.index('NPT "02" "coordsandpbc" 15000000')
        assert min_idx < npt_idx
    print("workflow generation OK")


def test_workflow_per_stage_overrides_placement() -> None:
    with tempfile.TemporaryDirectory() as td:
        project = _tmp_project(Path(td))
        project.stages = [
            StageSpec(kind="FEPmin", inputtype="NONE", numsteps=500000,
                      overrides={"FEP_lambdawindow": "0.01"}),
            StageSpec(kind="FEP", inputtype="coordsandpbc", numsteps=15000,
                      overrides={"FEP_lambdastart": "0.0", "FEP_lambdaend": "1.0"}),
        ]
        res = HW.generate_workflow_script(project)
        assert res.ok, res.error
        lines = res.script_text.splitlines()
        # the override line for a stage must appear immediately before that
        # stage's own call line.
        call_idx = next(i for i, l in enumerate(lines) if 'FEPmin "01"' in l)
        assert lines[call_idx - 1].strip() == "FEP_lambdawindow=0.01"
    print("per-stage override placement OK")


def test_workflow_validation() -> None:
    with tempfile.TemporaryDirectory() as td:
        project = _tmp_project(Path(td))

        project.pdb_path = Path(td) / "other_stem.pdb"
        project.pdb_path.write_text("x")
        problems = validate_project(project)
        assert any("same filename stem" in p for p in problems), problems
        res = HW.generate_workflow_script(project)
        assert not res.ok

        project2 = _tmp_project(Path(td))
        project2.stages = []
        problems2 = validate_project(project2)
        assert any("stages" in p for p in problems2), problems2

        project3 = _tmp_project(Path(td))
        project3.box_dims = (0.0, 0.0, 0.0)
        problems3 = validate_project(project3)
        assert any("Box dimensions" in p for p in problems3), problems3
    print("validation failure cases OK")


def test_cluster_script_generation() -> None:
    """NAMD's own per-exec-style invocation string is unchanged by
    containerization (still namd3 +p<N>/+devices 0/mpirun namd3) -- what
    changed is that it now reaches the container via --env NAMDEXECUTION=...
    rather than a bare `export` in the same shell that runs namd3 directly
    (see namd_jobkind.py's own docstring). One image for every exec style
    (NAMD_IMAGE_REF) -- entrypoint.sh picks the CPU or CUDA binary variant
    at run time via --env NAMD_VARIANT=..., not a second image to pull/pin."""
    for style, expected_namdexecution, expected_variant in [
        ("single_node", 'namd3 +p${SLURM_CPUS_PER_TASK}', "cpu"),
        ("multi_node_mpi", "mpirun namd3", "cpu"),
        ("gpu", 'namd3 +p${SLURM_CPUS_PER_TASK} +setcpuaffinity +devices 0', "cuda"),
    ]:
        target = HC.ClusterTarget(
            name="test", host_alias="testhost", account="acct123",
            partition="gpu-part", walltime="1-00:00:00", nodes=1,
            ntasks_per_node=1, cpus_per_task=16, gpus="H100:1" if style == "gpu" else "",
            modules=["gcc/11.5.0", "openmpi/4.1.7"],
            exec_style=style, work_dir="/scratch/me",
        )
        text = HC.generate_cluster_script(target, NJ._namd_invocation)
        assert "#SBATCH --time=1-00:00:00" in text
        assert "#SBATCH --partition=gpu-part" in text
        assert "#SBATCH --account=acct123" in text
        assert "module load gcc/11.5.0" in text
        assert "command -v apptainer || command -v singularity" in text
        assert f"--env NAMDEXECUTION={shlex.quote(expected_namdexecution)}" in text
        assert f"--env NAMD_VARIANT={expected_variant}" in text
        # the job runs the image downloaded to the resource's container folder, not a lazy docker:// pull
        assert "export PROTHUB_CONTAINER_DIR=/scratch/me/containers" in text
        assert f'"$PROTHUB_CONTAINER_DIR/{CJ.sif_name(NJ.NAMD_IMAGE_REF)}"' in text
        assert "docker://" not in text
        assert '/opt/namd/entrypoint.sh "$1"' in text
    print("cluster script generation OK (all 3 exec styles, containerized, one image + NAMD_VARIANT)")


def test_local_cluster_script_generation() -> None:
    """is_local=True must render a scheduler-free script: no #SBATCH/
    SLURM_CPU_BIND lines, and the CPU count inlined as a literal since
    $SLURM_CPUS_PER_TASK is never set outside a real Slurm job -- unaffected
    by containerization, this is still purely hpc_cluster.py's own preamble
    logic, the container-exec tail is the same regardless."""
    target = HC.ClusterTarget(
        name="workstation", host_alias="", cpus_per_task=8,
        exec_style="single_node", modules=["apptainer/1.3.0"],
        is_local=True, work_dir="/tmp/prothub_work",
    )
    text = HC.generate_cluster_script(target, NJ._namd_invocation)
    assert "#SBATCH" not in text
    assert "SLURM_CPU_BIND" not in text
    assert f"--env NAMDEXECUTION={shlex.quote('namd3 +p8')}" in text
    assert "--env NAMD_VARIANT=cpu" in text
    assert "module load apptainer/1.3.0" in text
    assert "export PROTHUB_CONTAINER_DIR=/tmp/prothub_work/containers" in text
    assert f'"$PROTHUB_CONTAINER_DIR/{CJ.sif_name(NJ.NAMD_IMAGE_REF)}"' in text

    # No modules configured -> no "module purge"/"module load" lines at all
    # (unlike a Slurm target, which always purges regardless).
    bare = HC.ClusterTarget(name="bare", host_alias="", cpus_per_task=4, is_local=True)
    text2 = HC.generate_cluster_script(bare, NJ._namd_invocation)
    assert "module" not in text2
    print("local (no-Slurm) cluster script generation OK")


def test_namd_container_invocation() -> None:
    """NAMD's invocation always targets the one combined image
    (NAMD_IMAGE_REF), picking the CPU or CUDA binary variant via
    --env NAMD_VARIANT=... instead -- a real behavioral choice, not just
    string templating, so it gets its own direct check beyond the full
    cluster-script text match above."""
    sif_ref = f'"$PROTHUB_CONTAINER_DIR/{CJ.sif_name(NJ.NAMD_IMAGE_REF)}"'
    assert NJ._namd_invocation("single_node", "4").count(sif_ref) == 1
    assert "docker://" not in NJ._namd_invocation("single_node", "4")
    assert "NAMD_VARIANT=cpu" in NJ._namd_invocation("single_node", "4")
    assert "NAMD_VARIANT=cpu" in NJ._namd_invocation("multi_node_mpi", "4")
    assert "NAMD_VARIANT=cuda" in NJ._namd_invocation("gpu", "4")
    assert sif_ref in NJ._namd_invocation("gpu", "4")
    print("NAMD container invocation OK (one image, CPU vs. GPU variant selection)")


def test_run_local() -> None:
    with tempfile.TemporaryDirectory() as td:
        dest = Path(td)
        # A trivial stand-in for a real generated cluster script: takes the
        # workflow script name as $1 (mirrors `bash cluster.sh workflow.sh`'s
        # real invocation shape) and just echoes it.
        (dest / "cluster.sh").write_text("#!/bin/bash\necho hello from $1\n")
        (dest / "workflow.sh").write_text("#!/bin/bash\n")

        res = HL.run_local(dest, "cluster.sh", "workflow.sh")
        assert res.ok, res.error
        assert res.process is not None
        res.process.wait(timeout=10)
        assert res.process.returncode == 0
        assert res.log_path is not None and res.log_path.exists()
        assert "hello from workflow.sh" in res.log_path.read_text()
    print("run_local OK")


def test_cluster_target_persistence() -> None:
    with tempfile.TemporaryDirectory() as td:
        path = Path(td) / "cluster_targets.json"
        assert HC.load_targets(path) == []

        t1 = HC.ClusterTarget(name="grete", host_alias="grete-host", modules=["namd/3.0.1-smp"])
        HC.upsert_target(t1, path)
        loaded = HC.load_targets(path)
        assert len(loaded) == 1 and loaded[0].name == "grete"

        # upsert replaces by name rather than duplicating
        t1b = HC.ClusterTarget(name="grete", host_alias="grete-host", account="new-acct")
        HC.upsert_target(t1b, path)
        loaded2 = HC.load_targets(path)
        assert len(loaded2) == 1 and loaded2[0].account == "new-acct"

        t2 = HC.ClusterTarget(name="emmy", host_alias="emmy-host")
        HC.upsert_target(t2, path)
        assert {t.name for t in HC.load_targets(path)} == {"grete", "emmy"}
    print("cluster target persistence OK")


def test_stage_project() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        project = _tmp_project(root / "src")
        target = HC.ClusterTarget(
            name="test-cluster", host_alias="testhost", partition="p",
            modules=["namd/3.0.1-smp"], exec_style="single_node",
        )
        dest = root / "staged"
        res = HE.stage_project(project, target, dest)
        assert res.ok, res.error

        assert (dest / "02_Simulation_Setup" / "00_generate_setup.sh").exists()
        assert (dest / "input" / "system.psf").exists()
        assert (dest / "input" / "system.pdb").exists()
        assert (dest / "parameters" / "par_test.prm").exists()
        assert (dest / "test_equi.sh").exists()
        assert (dest / "test_equi.sh").stat().st_mode & 0o111  # executable
        cluster_script = dest / "00_Common_Setup" / "test-cluster.sh"
        assert cluster_script.exists()
        assert cluster_script.stat().st_mode & 0o111
        assert (dest / HE.JOB_KIND_MARKER).read_text() == "namd"

        workflow_text = (dest / "test_equi.sh").read_text()
        direct = HW.generate_workflow_script(project)
        assert workflow_text == direct.script_text
    print("stage_project end-to-end OK")


def test_container_invocation() -> None:
    """Pure string-building check, no network: the runtime-detection prefix
    is present so the job works on a site with only "singularity" on PATH
    (confirmed the real, not hypothetical, case on a real cluster spike --
    see container_jobkind.py's own docstring) as well as one with
    "apptainer", and bind paths render as repeated --bind flags."""
    spec = CJ.ContainerJobSpec(image_ref="ghcr.io/apptainer/lolcow:latest",
                                command="cat /etc/os-release")
    line = CJ.invocation_for(spec)("single_node", "${SLURM_CPUS_PER_TASK}")
    assert "command -v apptainer || command -v singularity" in line
    assert '"$CONTAINER_RUNTIME" exec --nv docker://ghcr.io/apptainer/lolcow:latest cat /etc/os-release' in line

    spec2 = CJ.ContainerJobSpec(image_ref="ghcr.io/x/y:1", command="run.sh --flag",
                                 bind_paths=["/scratch:/scratch", "/data:/data:ro"])
    line2 = CJ.invocation_for(spec2)("single_node", "4")
    assert "--bind /scratch:/scratch --bind /data:/data:ro" in line2

    manifest = CJ.manifest_text(spec2)
    assert "image: ghcr.io/x/y:1" in manifest and "command: run.sh --flag" in manifest
    assert "/data:/data:ro" in manifest

    # env: a real Apptainer/Singularity flag (--env KEY=VALUE), not a
    # ProtHub invention -- NAMD's own containerized invocation depends on
    # this to pass its per-exec-style command through (see namd_jobkind.py).
    spec3 = CJ.ContainerJobSpec(image_ref="ghcr.io/x/y:1", command="run.sh",
                                 env={"FOO": "bar baz", "QUX": "1"})
    line3 = CJ.invocation_for(spec3)("single_node", "4")
    assert "--env FOO='bar baz'" in line3, line3
    assert "--env QUX=1" in line3, line3
    manifest3 = CJ.manifest_text(spec3)
    assert "env:" in manifest3 and "FOO=bar baz" in manifest3
    print("container invocation string-building OK (bind paths + env)")


def test_container_cluster_script_generation() -> None:
    """The full rendered script -- #SBATCH preamble (job-kind-agnostic, from
    hpc_cluster.py) + this kind's own tail -- for a real GPU target, since a
    containerized Boltz-style job is the concrete reason a container job kind
    exists at all (see the Jobs-tab plan)."""
    target = HC.ClusterTarget(
        name="rosa", host_alias="rosa", partition="all_gpu.p",
        walltime="00:30:00", gpus="1",
    )
    spec = CJ.ContainerJobSpec(image_ref="ghcr.io/apptainer/lolcow:latest",
                                command="cat /etc/os-release")
    text = HC.generate_cluster_script(target, CJ.invocation_for(spec))
    assert "#SBATCH --partition=all_gpu.p" in text
    assert "#SBATCH --gres=gpu:1" in text
    assert "command -v apptainer || command -v singularity" in text
    assert "docker://ghcr.io/apptainer/lolcow:latest cat /etc/os-release" in text
    print("container job cluster script generation OK (GPU target)")


def test_containerized_script_shaping() -> None:
    """``containerized``/``needs_gpu`` (StagePlan fields, set by boltz2/
    container job kinds) reshape the preamble: a job that lives wholly in its
    image must not drag the target's NAMD-era host module list or NAMD's own
    SLURM_CPU_BIND tweak into its script, and one that cannot run without a
    GPU must request one even when the target preset specifies no GPU count.
    Regression for a real failed Boltz-2 run: no --gres line -> CPU-only
    allocation -> 'No supported gpu backend found!'."""
    spec = CJ.ContainerJobSpec(image_ref="ghcr.io/x/y:tag", command="run")
    namd_target = HC.ClusterTarget(
        name="rosa", host_alias="rosa", partition="qblg.p", account="agqbl",
        modules=["hpc-env/12.2", "NAMD/3.0b4-multicore-CUDA"],
    )

    # NAMD's own kind (defaults) keeps rendering the module block, unchanged.
    namd_text = HC.generate_cluster_script(namd_target, NJ._namd_invocation)
    assert "module load NAMD/3.0b4-multicore-CUDA" in namd_text
    assert "SLURM_CPU_BIND" in namd_text

    # A containerized kind on the same target drops all of it.
    c_text = HC.generate_cluster_script(
        namd_target, CJ.invocation_for(spec), containerized=True, needs_gpu=True)
    assert "module purge" not in c_text and "module load" not in c_text
    assert "NAMD" not in c_text
    assert "SLURM_CPU_BIND" not in c_text
    assert "#SBATCH --account=agqbl" in c_text          # real #SBATCH lines stay
    assert "#SBATCH --gres=gpu:1" in c_text             # GPU requested despite gpus=""

    # needs_gpu doesn't override an explicit target GPU spec.
    gpu_target = HC.ClusterTarget(name="r", host_alias="r", gpus="H100:2")
    g_text = HC.generate_cluster_script(
        gpu_target, CJ.invocation_for(spec), containerized=True, needs_gpu=True)
    assert "#SBATCH --gres=gpu:H100:2" in g_text
    assert g_text.count("--gres=gpu:") == 1

    # containerized but no GPU need, no target GPU -> no --gres at all.
    plain = HC.generate_cluster_script(
        HC.ClusterTarget(name="r", host_alias="r", modules=["x/1"]),
        CJ.invocation_for(spec), containerized=True)
    assert "--gres" not in plain and "module load" not in plain

    # min_cpus is a floor, not an override: a larger target value wins.
    floor = HC.generate_cluster_script(
        HC.ClusterTarget(name="r", host_alias="r", cpus_per_task=2),
        CJ.invocation_for(spec), min_cpus=8)
    assert "#SBATCH --cpus-per-task=8" in floor
    bigger = HC.generate_cluster_script(
        HC.ClusterTarget(name="r", host_alias="r", cpus_per_task=16),
        CJ.invocation_for(spec), min_cpus=8)
    assert "#SBATCH --cpus-per-task=16" in bigger

    # local containerized target: host module list skipped there too.
    local_text = HC.generate_cluster_script(
        HC.ClusterTarget(name="ws", host_alias="", cpus_per_task=8, is_local=True,
                         modules=["NAMD/3.0b4-multicore-CUDA"]),
        CJ.invocation_for(spec), containerized=True)
    assert "module" not in local_text
    print("containerized script shaping OK (module block skipped, --gres forced)")


def test_container_stage_project() -> None:
    """End-to-end local staging through the real registered "container"
    JobKind (core.container_jobkind, imported for its registration side
    effect by hpc_engine.py) -- the same path test_stage_project already
    exercises for "namd", now for a second, structurally different kind, to
    confirm hpc_engine.stage_project()/hpc_cluster.generate_cluster_script()
    are genuinely job-kind-agnostic rather than incidentally only ever
    tested against one kind."""
    with tempfile.TemporaryDirectory() as td:
        dest = Path(td) / "staged"
        project = CJ.ContainerProject(
            name="lolcow-test",
            spec=CJ.ContainerJobSpec(image_ref="ghcr.io/apptainer/lolcow:latest",
                                      command="cat /etc/os-release"),
            cluster_target="rosa",
        )
        assert CJ.validate_project(project) == []
        target = HC.ClusterTarget(name="rosa", host_alias="rosa", partition="rosa_express.p")

        res = HE.stage_project(project, target, dest, job_kind="container")
        assert res.ok, res.error

        manifest = dest / "lolcow-test.manifest.txt"
        assert manifest.exists()
        assert "ghcr.io/apptainer/lolcow:latest" in manifest.read_text()
        cluster_script = dest / "lolcow-test.sh"
        assert cluster_script.exists()
        assert cluster_script.stat().st_mode & 0o111  # executable
        text = cluster_script.read_text()
        assert "#SBATCH --partition=rosa_express.p" in text
        assert "docker://ghcr.io/apptainer/lolcow:latest cat /etc/os-release" in text
        assert (dest / HE.JOB_KIND_MARKER).read_text() == "container"
    print("container job stage_project end-to-end OK")


def test_boltz2_jobkind() -> None:
    """Boltz-2's own project validation, YAML-input generation (a real,
    verified schema -- fetched directly from
    github.com/jwohlwend/boltz/blob/main/docs/prediction.md, not assumed),
    and end-to-end local staging through the real registered "boltz2" kind."""
    bad = B2.Boltz2Project(name="", sequence="MKTZ1", cluster_target="")
    problems = B2.validate_project(bad)
    assert any("Job name" in p for p in problems)
    assert any("non-amino-acid" in p for p in problems), problems
    assert any("cluster target" in p for p in problems)

    good = B2.Boltz2Project(name="pred1", sequence="mktayiakqrq", cluster_target="rosa")
    assert B2.validate_project(good) == []

    yaml_text = B2._input_yaml(good)
    assert "version: 1" in yaml_text
    assert "sequence: MKTAYIAKQRQ" in yaml_text, "sequence must be upper-cased for Boltz's own schema"
    assert "templates:" not in yaml_text

    with tempfile.TemporaryDirectory() as td:
        template = Path(td) / "template.cif"
        template.write_text("data_template\n")
        with_template = B2.Boltz2Project(name="pred2", sequence="MKT", template_path=template,
                                          cluster_target="rosa")
        assert B2.validate_project(with_template) == []
        yaml2 = B2._input_yaml(with_template)
        assert "templates:" in yaml2 and "cif: template.cif" in yaml2

        # a non-.cif template is a validation error, not a silent pass-through
        # -- Boltz-2's own templates: input only accepts CIF.
        bad_template = Path(td) / "template.pdb"
        bad_template.write_text("ATOM\n")
        wrong_ext = B2.Boltz2Project(name="pred3", sequence="MKT", template_path=bad_template,
                                      cluster_target="rosa")
        assert any("mmCIF" in p for p in B2.validate_project(wrong_ext))

        dest = Path(td) / "staged"
        # A target set up for NAMD (its own module list) and with no GPU count:
        # the staged Boltz-2 script must still request a GPU and must not carry
        # the NAMD module load -- see test_containerized_script_shaping.
        namd_target = HC.ClusterTarget(name="rosa", host_alias="rosa",
                                        modules=["hpc-env/12.2", "NAMD/3.0b4-multicore-CUDA"])
        res = HE.stage_project(with_template, namd_target, dest, job_kind="boltz2")
        assert res.ok, res.error
        assert (dest / "job.yaml").read_text() == yaml2
        assert (dest / "template.cif").exists()
        assert (dest / HE.JOB_KIND_MARKER).read_text() == "boltz2"
        cluster_script = dest / "pred2.sh"
        assert cluster_script.exists() and cluster_script.stat().st_mode & 0o111
        script_text = cluster_script.read_text()
        assert '/opt/boltz/entrypoint.sh "job.yaml"' in script_text
        assert "#SBATCH --gres=gpu:1" in script_text
        assert "#SBATCH --cpus-per-task=8" in script_text   # min_cpus floor (DataLoader/mem)
        assert "NAMD" not in script_text and "module load" not in script_text

    kind = JK.get("boltz2")
    assert kind is not None and kind.label == "Boltz-2"
    assert {spec.key for spec in kind.outputs} == {"structure", "confidence"}
    print("boltz2_jobkind OK (validation, YAML schema, staging, registration)")


def test_gromacs_jobkind() -> None:
    """GROMACS's own project validation, the grompp/mdrun workflow-script
    chaining (reading each stage's effective `continuation` back out of its
    already-rendered .mdp file -- see gromacs_jobkind._mdp_continuation),
    the multi_node_mpi rejection, and end-to-end local staging through the
    real registered "gromacs" kind."""
    from prothub.builds.gromacsprep import mdp as MDP

    bad = GJ.GromacsProject(simname="", cluster_target="")
    problems = GJ.validate_project(bad)
    assert any("Simulation name" in p for p in problems), problems
    assert any("Topology" in p for p in problems), problems
    assert any("No simulation stages" in p for p in problems), problems
    assert any("cluster target" in p for p in problems), problems

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        top_path, gro_path = td / "system.top", td / "system.gro"
        top_path.write_text("; placeholder topology\n")
        gro_path.write_text("placeholder\n0\n")

        # minimize/nvt both have continuation=no by default; npt continues
        # from nvt's own checkpoint -- see builds.gromacsprep.mdp's own
        # _STAGE_KIND_DEFAULTS.
        stage_specs = [MDP.GromacsStageSpec(kind="minimize", name="01_minimize"),
                      MDP.GromacsStageSpec(kind="nvt", name="02_nvt"),
                      MDP.GromacsStageSpec(kind="npt", name="03_npt")]
        mdp_paths = {}
        for spec in stage_specs:
            p = td / f"{spec.name}.mdp"
            p.write_text(MDP.render_mdp(spec))
            mdp_paths[spec.name] = p

        assert GJ._mdp_continuation(mdp_paths["01_minimize"]) is False
        assert GJ._mdp_continuation(mdp_paths["02_nvt"]) is False
        assert GJ._mdp_continuation(mdp_paths["03_npt"]) is True

        good = GJ.GromacsProject(simname="run1", top_path=top_path, gro_path=gro_path,
                                 mdp_paths=mdp_paths, cluster_target="rosa")
        assert GJ.validate_project(good) == []

        missing_mdp = GJ.GromacsProject(simname="run2", top_path=top_path, gro_path=gro_path,
                                        mdp_paths={"01_minimize": td / "does_not_exist.mdp"},
                                        cluster_target="rosa")
        assert any("does_not_exist.mdp" in p for p in GJ.validate_project(missing_mdp))

        workflow_res = GJ._generate_workflow_script(good)
        assert workflow_res.ok, workflow_res.error
        lines = workflow_res.script.splitlines()
        assert "gmx grompp -f 01_minimize.mdp -c system.gro -p system.top -o 01_minimize.tpr" in lines
        assert "gmx mdrun -deffnm 01_minimize" in lines
        assert "gmx grompp -f 02_nvt.mdp -c 01_minimize.gro -p system.top -o 02_nvt.tpr" in lines, (
            "nvt must not continue from minimize's checkpoint (continuation=no)")
        assert ("gmx grompp -f 03_npt.mdp -c 02_nvt.gro -p system.top -o 03_npt.tpr "
               "-t 02_nvt.cpt") in lines, "npt must continue from nvt's own checkpoint"

        # A target set up for NAMD (its own module list), CPU-only: the
        # staged GROMACS script must drop that module load (containerized)
        # but must NOT request a GPU, unlike Boltz-2's own always-GPU case
        # -- see test_containerized_script_shaping for the general
        # mechanism this exercises end to end.
        dest = td / "staged"
        namd_target = HC.ClusterTarget(name="rosa", host_alias="rosa",
                                       modules=["hpc-env/12.2", "NAMD/3.0b4-multicore-CUDA"],
                                       exec_style="single_node")
        res = HE.stage_project(good, namd_target, dest, job_kind="gromacs")
        assert res.ok, res.error
        assert (dest / "system.top").read_text() == top_path.read_text()
        assert (dest / "system.gro").read_text() == gro_path.read_text()
        for name in mdp_paths:
            assert (dest / f"{name}.mdp").exists()
        assert (dest / HE.JOB_KIND_MARKER).read_text() == "gromacs"

        workflow_script = dest / "run1_run.sh"
        assert workflow_script.exists() and workflow_script.stat().st_mode & 0o111
        assert workflow_script.read_text() == workflow_res.script

        cluster_script = dest / "run1.sh"
        assert cluster_script.exists() and cluster_script.stat().st_mode & 0o111
        script_text = cluster_script.read_text()
        assert '/opt/gromacs/entrypoint.sh "$1"' in script_text
        assert "--env GROMACS_VARIANT=cpu" in script_text
        assert "NAMD" not in script_text and "module load" not in script_text
        assert "#SBATCH --gres=gpu" not in script_text, (
            "single_node must not request a GPU -- unlike Boltz-2, GROMACS runs fine CPU-only")

        # A gpu-exec-style target: GROMACS_VARIANT switches to cuda and a
        # GPU is requested.
        gpu_dest = td / "staged_gpu"
        gpu_target = HC.ClusterTarget(name="rosa-gpu", host_alias="rosa", exec_style="gpu")
        gpu_res = HE.stage_project(good, gpu_target, gpu_dest, job_kind="gromacs")
        assert gpu_res.ok, gpu_res.error
        gpu_script_text = (gpu_dest / "run1.sh").read_text()
        assert "--env GROMACS_VARIANT=cuda" in gpu_script_text
        assert "#SBATCH --gres=gpu:1" in gpu_script_text

        # multi_node_mpi is explicitly rejected, not silently mis-run.
        mpi_target = HC.ClusterTarget(name="rosa-mpi", host_alias="rosa",
                                      exec_style="multi_node_mpi")
        mpi_res = HE.stage_project(good, mpi_target, td / "staged_mpi", job_kind="gromacs")
        assert not mpi_res.ok
        assert "multi_node_mpi" in mpi_res.error, mpi_res.error

    kind = JK.get("gromacs")
    assert kind is not None and kind.label == "GROMACS"
    assert {spec.key for spec in kind.outputs} == {"structure", "trajectory"}
    print("gromacs_jobkind OK (validation, workflow chaining via continuation, "
          "multi_node_mpi rejection, staging, registration)")


def test_ssh_config_parsing() -> None:
    if not HPC.HAVE_PARAMIKO:
        print("SKIP: paramiko not installed — ssh config parsing test unavailable")
        return
    with tempfile.TemporaryDirectory() as td:
        cfg = Path(td) / "config"
        cfg.write_text(
            "Host *\n"
            "    ServerAliveInterval 60\n"
            "\n"
            "Host grete\n"
            "    HostName glogin-gpu.hpc.example.org\n"
            "    User myuser\n"
            "    Port 2222\n"
            "    IdentityFile ~/.ssh/id_ed25519\n"
            "\n"
            "Host emmy\n"
            "    HostName glogin.hpc.example.org\n"
        )
        hosts = HPC.list_ssh_hosts(cfg)
        names = {h.alias for h in hosts}
        assert names == {"grete", "emmy"}, names   # "Host *" excluded

        grete = next(h for h in hosts if h.alias == "grete")
        assert grete.hostname == "glogin-gpu.hpc.example.org"
        assert grete.user == "myuser"
        assert grete.port == 2222
        assert grete.identity_file and "id_ed25519" in grete.identity_file
    print("ssh config parsing OK")


def test_list_remote_dir_and_pull_directory() -> None:
    with tempfile.TemporaryDirectory() as td:
        remote_root = Path(td) / "remote"
        remote_root.mkdir()
        (remote_root / "sub").mkdir()
        (remote_root / "a.txt").write_text("hello")
        (remote_root / "sub" / "b.txt").write_text("world")

        client = _FakeSFTPClient(remote_root)

        listing = HPC.list_remote_dir(client, "/")
        assert listing.ok, listing.error
        names = {e.name for e in listing.entries}
        assert names == {"sub", "a.txt"}, names
        assert listing.entries[0].name == "sub" and listing.entries[0].is_dir, (
            "dirs must sort before files")

        local_dir = Path(td) / "local"
        res = HPC.pull_directory(client, "/", local_dir)
        assert res.ok, res.error
        assert res.n_files == 2
        assert (local_dir / "a.txt").read_text() == "hello"
        assert (local_dir / "sub" / "b.txt").read_text() == "world"
    print("list_remote_dir + pull_directory OK")


def test_push_pull_round_trip() -> None:
    with tempfile.TemporaryDirectory() as td:
        remote_root = Path(td) / "remote_fs"
        remote_root.mkdir()
        client = _FakeSFTPClient(remote_root)

        local_src = Path(td) / "src"
        (local_src / "nested").mkdir(parents=True)
        (local_src / "top.txt").write_text("top")
        (local_src / "nested" / "deep.txt").write_text("deep")

        push_res = HPC.push_directory(client, local_src, "/proj")
        assert push_res.ok, push_res.error
        assert push_res.n_files == 2

        local_dst = Path(td) / "dst"
        pull_res = HPC.pull_directory(client, "/proj", local_dst)
        assert pull_res.ok, pull_res.error
        assert pull_res.n_files == 2
        assert (local_dst / "top.txt").read_text() == "top"
        assert (local_dst / "nested" / "deep.txt").read_text() == "deep"
    print("push/pull round trip OK")


def test_push_directory_preserves_permissions() -> None:
    """Regression test for a real bug: sftp.put() copies file *content*
    only, not Unix permission bits, so a pushed .sh script silently landed
    non-executable on the remote end (whatever the server's default create
    mode/umask gives it) even though hpc_engine.stage_project() had already
    chmod'd it executable locally. push_directory must chmod each file
    remotely to its local mode right after uploading it."""
    with tempfile.TemporaryDirectory() as td:
        local_src = Path(td) / "src"
        local_src.mkdir()
        script = local_src / "run.sh"
        script.write_text("#!/bin/bash\necho hi\n")
        script.chmod(0o755)
        data = local_src / "data.txt"
        data.write_text("plain data\n")
        data.chmod(0o644)

        remote_root = Path(td) / "remote_fs"
        remote_root.mkdir()
        client = _FakeSFTPClient(remote_root)

        res = HPC.push_directory(client, local_src, "/proj")
        assert res.ok, res.error

        pushed_script = remote_root / "proj" / "run.sh"
        pushed_data = remote_root / "proj" / "data.txt"
        assert (pushed_script.stat().st_mode & 0o777) == 0o755, oct(pushed_script.stat().st_mode)
        assert (pushed_data.stat().st_mode & 0o777) == 0o644, oct(pushed_data.stat().st_mode)
    print("push_directory preserves permissions OK (executable bit survives)")


def test_job_status_parsing() -> None:
    running_client = _FakeClient({"squeue": "RUNNING\n"})
    res = HPC.job_status(running_client, "123456")
    assert res.ok and res.state == "RUNNING", res
    assert not res.is_terminal

    # squeue reports nothing (job aged out of the scheduler's live queue) ->
    # falls back to sacct for the terminal state.
    done_client = _FakeClient({"squeue": "", "sacct": "COMPLETED\n"})
    res2 = HPC.job_status(done_client, "123456")
    assert res2.ok and res2.state == "COMPLETED", res2
    assert res2.is_terminal

    # regression: an aged-out job makes real squeue write
    # "slurm_load_jobs error: Invalid job id specified" to *stderr* with
    # empty stdout -- job_status must not merge that into the parsed state
    # (previously did via a stray 2>&1) and must still fall through to sacct.
    aged_out_client = _FakeClient({
        "squeue": ("", 1, "slurm_load_jobs error: Invalid job id specified\n"),
        "sacct": "COMPLETED\n",
    })
    res3 = HPC.job_status(aged_out_client, "123456")
    assert res3.ok and res3.state == "COMPLETED", (
        "stderr from an aged-out squeue must not leak into the parsed state", res3)
    assert res3.is_terminal
    print("job_status parsing OK (squeue hit + sacct fallback + aged-out-job stderr ignored)")


def test_partition_scan_parsing() -> None:
    client = _FakeClient({"sinfo": "rosa.p\nqblg.p*\nrosa.p\n"})
    res = HPC.list_partitions(client)
    assert res.ok, res.error
    assert res.partitions == ["qblg.p", "rosa.p"], res.partitions
    assert res.default == "qblg.p", res.default
    print("partition scan parsing OK (default marker stripped, dedup'd)")


def test_submit_job_id_parsing() -> None:
    ok_client = _FakeClient({"sbatch": "Submitted batch job 123456\n"})
    res = HPC.submit_job(ok_client, "/remote/proj", "grete.sh", "equi.sh")
    assert res.ok and res.job_id == "123456", res

    bad_client = _FakeClient({"sbatch": "sbatch: error: invalid partition specified\n"})
    res2 = HPC.submit_job(bad_client, "/remote/proj", "grete.sh", "equi.sh")
    assert not res2.ok
    print("submit job-id parsing OK")


def test_module_avail_parsing() -> None:
    client = _FakeClient({
        "module -t avail": "gcc/11.5.0\nopenmpi/4.1.7\nnamd/3.0.1-smp\n---- /opt/modules ----\n",
    })
    mods = HPC.list_available_modules(client)
    assert "namd/3.0.1-smp" in mods and "gcc/11.5.0" in mods
    assert not any(m.startswith("-") for m in mods)
    print("module avail parsing OK")


def test_spider_prerequisite_parsing() -> None:
    text = (
        'Lmod has detected the following error while processing the given module(s):\n\n'
        '    namd/3.0.1-smp:\n\n'
        '  You will need to load all module(s) on any one of the lines below '
        'before the "namd/3.0.1-smp" module is available to load:\n\n'
        '      gcc/11.5.0  openmpi/4.1.7\n\n'
    )
    order = HPC._parse_spider_prerequisites(text, "namd/3.0.1-smp")
    assert order == ["gcc/11.5.0", "openmpi/4.1.7", "namd/3.0.1-smp"], order

    # No prerequisite block found (e.g. a module with none, or a module system
    # that doesn't support `spider`) -> best-effort fallback to just the module.
    order2 = HPC._parse_spider_prerequisites("no useful info here", "namd/3.0.1-smp")
    assert order2 == ["namd/3.0.1-smp"]
    print("spider prerequisite parsing OK")


def test_spider_module_end_to_end() -> None:
    client = _FakeClient({
        "module spider": (
            'You will need to load all module(s) on any one of the lines below '
            'before the "namd/3.0.1-smp" module is available to load:\n\n'
            '      gcc/11.5.0  openmpi/4.1.7\n'
        ),
    })
    res = HPC.spider_module(client, "namd/3.0.1-smp")
    assert res.ok
    assert res.load_order == ["gcc/11.5.0", "openmpi/4.1.7", "namd/3.0.1-smp"], res.load_order
    print("spider_module end-to-end OK")


def test_spider_search_parsing() -> None:
    # Multiple versions match -> a "Versions:" block.
    multi = (
        '------------------------------------------------------------------\n'
        '  namd:\n'
        '------------------------------------------------------------------\n'
        '     Versions:\n'
        '        namd/2.14\n'
        '        namd/3.0.1-smp\n'
        '\n'
        '------------------------------------------------------------------\n'
        '  For detailed information about a specific "namd" package...\n'
    )
    assert HPC._parse_spider_search(multi, "namd") == ["namd/2.14", "namd/3.0.1-smp"]

    # Exactly one version matches -> named directly in the section header.
    single = (
        '------------------------------------------------------------------\n'
        '  namd: namd/3.0.1-smp\n'
        '------------------------------------------------------------------\n'
        '    This module can be loaded directly: module load namd/3.0.1-smp\n'
    )
    assert HPC._parse_spider_search(single, "namd") == ["namd/3.0.1-smp"]

    # No match at all -> [].
    assert HPC._parse_spider_search("no matches found", "namd") == []

    client = _FakeClient({"module spider": multi})
    res = HPC.spider_search(client, "namd")
    assert res.ok and res.modules == ["namd/2.14", "namd/3.0.1-smp"], res
    print("spider_search parsing OK (multi-version block, single-version header, no match)")


def test_connect_identity_file_override() -> None:
    """identity_file passed to connect() must win over whatever
    ~/.ssh/config would otherwise resolve — verified via the real kwargs
    HPC.connect() builds and hands to paramiko.SSHClient.connect(), without
    needing an actual reachable host (the fake raises immediately after
    recording its kwargs; HPC.connect() catches that and reports failure,
    same as any other connect error)."""
    if not HPC.HAVE_PARAMIKO:
        print("SKIP: paramiko not installed — identity_file override test unavailable")
        return

    calls = []

    class _FakeSSHClient:
        def load_system_host_keys(self): pass
        def load_host_keys(self, path): pass
        def set_missing_host_key_policy(self, policy): pass
        def connect(self, **kwargs):
            calls.append(kwargs)
            raise OSError("no real network in this test")

    orig_cls = HPC.paramiko.SSHClient
    HPC.paramiko.SSHClient = _FakeSSHClient
    try:
        HPC.connect("some-unconfigured-host", identity_file="/tmp/my_override_key")
    finally:
        HPC.paramiko.SSHClient = orig_cls

    assert calls and calls[0].get("key_filename") == "/tmp/my_override_key", calls
    print("connect(identity_file=...) override OK")


def test_write_read_remote_text() -> None:
    with tempfile.TemporaryDirectory() as td:
        remote_root = Path(td) / "remote"
        remote_root.mkdir()
        client = _FakeSFTPClient(remote_root)

        assert HPC.write_remote_text(client, "/marker.txt", "123456")
        assert HPC.read_remote_text(client, "/marker.txt") == "123456"
        assert HPC.read_remote_text(client, "/does_not_exist.txt") is None
    print("write/read remote text OK (round trip + missing file -> None)")


def test_sim_log_selection() -> None:
    assert SL.numbered_stage_dirs(["01_minimize", "02_NPT", "input", "parameters"]) == \
        ["01_minimize", "02_NPT"]
    assert SL.numbered_stage_dirs(["input", "parameters"]) == [], "no stage dirs -> []"
    assert SL.numbered_stage_dirs([]) == []
    # numeric, not lexicographic -- rep 10 (the engine's own "_0" + raw
    # integer numbering) must sort after rep 9 despite "01_09" > "01_010" as
    # strings.
    assert SL.numbered_dcd_files(["01_09.dcd", "01_010.dcd", "01_01.dcd"]) == \
        ["01_01.dcd", "01_09.dcd", "01_010.dcd"]
    assert SL.numbered_dcd_files(["01_01.conf", "01_01.log"]) == [], "only *.dcd counts"
    print("sim_log stage/dcd selection OK (numeric-aware sort, *.dcd-only filter)")


def test_discover_trajectory_files() -> None:
    """The doubly-nested work_dir/<name>/<name>/<NN>_<kind>/ layout the
    vendored NAMD engine produces (see sim_log.py's module docstring) --
    this is now what namd_jobkind.py's own "trajectory" JobOutputSpec
    discovers post-pull, in place of the old log-tailing this replaced."""
    with tempfile.TemporaryDirectory() as td:
        run_dir = Path(td) / "myrun" / "myrun"
        stage1 = run_dir / "01_minimize"
        stage2 = run_dir / "02_NPT"
        stage1.mkdir(parents=True)
        stage2.mkdir(parents=True)
        (stage1 / "01_01.dcd").write_bytes(b"a")
        (stage1 / "01_02.dcd").write_bytes(b"b")  # restart -- must sort after 01_01
        (stage2 / "02_01.dcd").write_bytes(b"c")

        files = SL.discover_trajectory_files(run_dir)
        assert [f.name for f in files] == ["01_01.dcd", "01_02.dcd", "02_01.dcd"], files

        assert SL.discover_trajectory_files(Path(td) / "does_not_exist") == []
        empty = Path(td) / "queued" / "queued"
        empty.mkdir(parents=True)
        assert SL.discover_trajectory_files(empty) == [], "a run dir with no stage output yet -> []"
    print("discover_trajectory_files OK (stage + restart-rep chronological order)")


def test_job_status_module() -> None:
    """core.job_status: the status.json contract's parse/read half (see that
    module's docstring for why this replaced sim_log.py's own log-tail-based
    classification)."""
    ok = JS.parse_status('{"state": "running", "message": "Running 02_equil.", "updated_at": "x"}')
    assert ok.ok and ok.state == "running" and ok.message == "Running 02_equil."
    assert not ok.is_terminal
    done = JS.parse_status('{"state": "completed", "message": "Finished."}')
    assert done.ok and done.is_terminal
    assert not JS.parse_status("not json").ok
    assert not JS.parse_status('{"state": "bogus"}').ok, "an unrecognized state must not silently pass"

    with tempfile.TemporaryDirectory() as td:
        run_dir = Path(td) / "run"
        run_dir.mkdir()
        # no status.json yet -> "unknown", not an error (queued/not-yet-tracked).
        missing = JS.local_job_status(run_dir)
        assert missing.ok and missing.state == "unknown"

        (run_dir / JS.STATUS_FILENAME).write_text('{"state": "failed", "message": "boom"}')
        failed = JS.local_job_status(run_dir)
        assert failed.ok and failed.state == "failed" and failed.message == "boom"

        # remote counterpart, via the same fake SFTP-backed client every
        # other remote-text test in this file uses.
        remote_root = Path(td) / "remote"
        remote_run = remote_root / "work" / "myjob"
        remote_run.mkdir(parents=True)
        (remote_run / JS.STATUS_FILENAME).write_text('{"state": "running", "message": "starting"}')
        client = _FakeSFTPClient(remote_root)
        remote_status = JS.remote_job_status(client, "/work/myjob")
        assert remote_status.ok and remote_status.state == "running"
        assert JS.remote_job_status(client, "/work/does_not_exist").state == "unknown"
    print("job_status module OK (parse/local/remote, missing/malformed -> unknown/not-ok)")


def test_collect_outputs() -> None:
    """JobOutputSpec discovery (job_status.collect_outputs) against the real
    registered "namd" kind's own declared outputs -- a pulled run directory
    with a recognizable input PDB and a multi-stage trajectory must resolve
    both; one with neither must report them as declared-but-empty, not be
    dropped or raise."""
    kind = JK.get("namd")
    assert kind is not None
    with tempfile.TemporaryDirectory() as td:
        dest = Path(td)
        (dest / "input").mkdir()
        (dest / "input" / "system.pdb").write_text("ATOM\n")
        # dest plays the role of the pulled work_dir/<name> directory itself
        # (pull_directory copies remote_dir's *contents* into dest, no extra
        # "<name>/" level) -- the nested run output one level under that is
        # dest/<name>/<NN>_<kind>/, matching the "mkcd $simname" the vendored
        # engine does inside the already <name>-named staged folder.
        run_dir = dest / "myjob" / "01_minimize"
        run_dir.mkdir(parents=True)
        (run_dir / "01_01.dcd").write_bytes(b"x")

        collected = JS.collect_outputs(kind, dest, "myjob")
        by_key = {c.key: c for c in collected}
        assert by_key["structure"].kind == "structure"
        assert [p.name for p in by_key["structure"].paths] == ["system.pdb"]
        assert [p.name for p in by_key["trajectory"].paths] == ["01_01.dcd"]

    with tempfile.TemporaryDirectory() as td2:
        empty = JS.collect_outputs(kind, Path(td2), "nothing-here")
        assert {c.key for c in empty} == {"structure", "trajectory"}
        assert all(c.paths == [] for c in empty), "declared but not found -> [], not dropped"
    print("collect_outputs OK (found + declared-but-empty, via the real 'namd' kind)")


def test_boltz2_collect_outputs() -> None:
    """JobOutputSpec discovery against the real registered "boltz2" kind's
    own declared outputs, under boltz predict's real (not first-assumed)
    output layout -- caught by an actual run on Rosa: boltz wraps its
    predictions/ directory in its own boltz_results_<stem>/ directory, not
    directly under the run directory as boltz2_jobkind.py first assumed
    (from the docs page cited in its own module docstring, which didn't
    mention this wrapping directory); collect_outputs against the earlier,
    wrong pattern silently found nothing despite the files genuinely
    existing."""
    kind = JK.get("boltz2")
    assert kind is not None
    with tempfile.TemporaryDirectory() as td:
        dest = Path(td)
        pred_dir = dest / "boltz_results_job" / "predictions" / "job"
        pred_dir.mkdir(parents=True)
        (pred_dir / "job_model_0.cif").write_text("data_job\n")
        (pred_dir / "confidence_job_model_0.json").write_text("{}")

        collected = JS.collect_outputs(kind, dest, "boltz2-pilot")
        by_key = {c.key: c for c in collected}
        assert [p.name for p in by_key["structure"].paths] == ["job_model_0.cif"]
        assert [p.name for p in by_key["confidence"].paths] == ["confidence_job_model_0.json"]
    print("boltz2 collect_outputs OK (real boltz_results_<stem>/predictions/<stem>/ layout)")


def test_gromacs_collect_outputs() -> None:
    """JobOutputSpec discovery against the real registered "gromacs" kind's
    own declared outputs: the unchanged input system.gro ("structure") and
    every *.xtc trajectory file any stage produced ("trajectory")."""
    kind = JK.get("gromacs")
    assert kind is not None
    with tempfile.TemporaryDirectory() as td:
        dest = Path(td)
        (dest / "system.gro").write_text("placeholder\n0\n")
        (dest / "system.top").write_text("; placeholder\n")
        (dest / "02_nvt.xtc").write_bytes(b"\x00")
        (dest / "03_npt.xtc").write_bytes(b"\x00")

        collected = JS.collect_outputs(kind, dest, "gromacs-pilot")
        by_key = {c.key: c for c in collected}
        assert [p.name for p in by_key["structure"].paths] == ["system.gro"]
        assert [p.name for p in by_key["trajectory"].paths] == ["02_nvt.xtc", "03_npt.xtc"]

        # a still-running/failed job with no trajectory yet must report []
        # for that output, not an error.
        empty = JS.collect_outputs(kind, Path(tempfile.mkdtemp()), "gromacs-pilot")
        by_key_empty = {c.key: c for c in empty}
        assert by_key_empty["trajectory"].paths == []
    print("gromacs collect_outputs OK (system.gro + *.xtc, empty-dir case)")


def test_job_kind_image_ref() -> None:
    """Every curated, container-backed job kind declares a fixed image_ref --
    the Jobs tab's own "Containers" section lists exactly the kinds with
    image_ref set, generically, via core.hpc_jobkind's own registry. The
    generic "container" kind's own image is arbitrary and typed per-project
    instead, so it deliberately declares none (not listed in Containers --
    its image field stays in that kind's own "Container job" section)."""
    namd_kind = JK.get("namd")
    assert namd_kind is not None and namd_kind.image_ref == NJ.NAMD_IMAGE_REF

    boltz2_kind = JK.get("boltz2")
    assert boltz2_kind is not None and boltz2_kind.image_ref == B2.BOLTZ2_IMAGE_REF

    gromacs_kind = JK.get("gromacs")
    assert gromacs_kind is not None and gromacs_kind.image_ref == GJ.GROMACS_IMAGE_REF

    container_kind = JK.get("container")
    assert container_kind is not None and container_kind.image_ref is None
    print("JobKind.image_ref OK (namd/boltz2/gromacs fixed constants, container declares none)")


def test_image_pull_module() -> None:
    """Downloading a curated image into the resource's container folder, and scanning that folder for
    what is already there. Exercised against a fake SSH client (no network) so the suite runs
    everywhere; the real Slurm pull job was proven directly against Rosa earlier."""
    assert IP.sanitize_image_ref("ghcr.io/x/y:tag") == "ghcr.io_x_y_tag"
    assert CJ.sif_name("ghcr.io/x/y:tag") == "ghcr.io_x_y_tag.sif"

    # The pull must not be able to hurt the node it runs on. It builds on node-local scratch with the runtime's
    # cache, build dir and even $HOME redirected there (the default cache under a shared home has left pulls
    # idle and unkillable), runs at lowest priority under a hard time limit, and only a finished image is
    # copied to the shared folder, under a per-job name, then renamed into place.
    line = CJ.pull_invocation("ghcr.io/x/y:tag")("single_node", "4")
    assert "command -v apptainer || command -v singularity" in line
    assert 'SIF="$PROTHUB_CONTAINER_DIR/ghcr.io_x_y_tag.sif"' in line
    assert 'mkdir -p "$PROTHUB_CONTAINER_DIR"' in line
    assert 'PULL_SCRATCH=$(mktemp -d "${TMPDIR:-/tmp}/prothub-pull.XXXXXX")' in line
    assert 'HOME="$PULL_SCRATCH/home"' in line
    assert 'SINGULARITY_CACHEDIR="$PULL_SCRATCH/cache"' in line and 'APPTAINER_CACHEDIR="$PULL_SCRATCH/cache"' in line
    assert f"timeout --kill-after=60 {CJ.PULL_TIMEOUT_S}" in line and "nice -n 19" in line
    assert 'pull --force "$PULL_SCRATCH/image.sif" docker://ghcr.io/x/y:tag' in line
    assert 'PART="$SIF.part.${SLURM_JOB_ID:-$$}"' in line
    assert 'cp "$PULL_SCRATCH/image.sif" "$PART" && mv -f "$PART" "$SIF"' in line
    assert "trap" in line and "exit 1" in line
    assert "~/.singularity" not in line and "$HOME/.singularity" not in line

    # Run the real script against a fake runtime: the cache and home are under $TMPDIR (never the user's home),
    # the image ends up in the container folder, nothing is left behind -- on success or failure.
    import subprocess
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        (td / "bin").mkdir(); (td / "scratch").mkdir(); (td / "home").mkdir()
        (td / "bin" / "singularity").write_text(
            '#!/bin/bash\n'
            'echo "home=$HOME cache=$SINGULARITY_CACHEDIR acache=$APPTAINER_CACHEDIR tmp=$SINGULARITY_TMPDIR" > "$FAKE_LOG"\n'
            'mkdir -p "$SINGULARITY_CACHEDIR"; touch "$SINGULARITY_CACHEDIR/blob"\n'
            '[ "$FAKE_FAIL" = 1 ] && exit 3\n'
            'echo sif > "$3"\n')
        (td / "bin" / "singularity").chmod(0o755)
        script = td / "pull.sh"
        script.write_text("set -u\n" + line + "\n")

        def run(fail):
            env = {"PATH": f"{td/'bin'}:/usr/bin:/bin", "HOME": str(td / "home"), "TMPDIR": str(td / "scratch"),
                   "PROTHUB_CONTAINER_DIR": str(td / "containers"), "FAKE_LOG": str(td / "log"),
                   "FAKE_FAIL": "1" if fail else "0", "SLURM_JOB_ID": "77"}
            return subprocess.run(["bash", str(script)], env=env, capture_output=True, text=True)
        ok = run(False)
        assert ok.returncode == 0, ok.stderr
        sif = td / "containers" / "ghcr.io_x_y_tag.sif"
        assert sif.exists() and [f.name for f in (td / "containers").iterdir()] == [sif.name], "image only, no .part"
        seen = (td / "log").read_text()
        assert f"home={td}/scratch/prothub-pull." in seen and f"cache={td}/scratch/prothub-pull." in seen, seen
        assert f"acache={td}/scratch/prothub-pull." in seen and f"tmp={td}/scratch/prothub-pull." in seen, seen
        assert str(td / "home") + " " not in seen and "home=" + str(td / "home") + " " not in seen, \
            "the runtime must not see the user's real home"
        assert not list((td / "scratch").iterdir()), "the scratch dir must be removed after a pull"
        sif.unlink()
        bad = run(True)
        assert bad.returncode == 1 and "did not complete" in bad.stderr, bad.stderr
        assert not list((td / "containers").glob("*")), "a failed pull leaves no image and no .part"
        assert not list((td / "scratch").iterdir()), "the scratch dir must be removed after a failed pull too"

    # The job request is the smallest the site allows: a target asking for a GPU, many CPUs, modules and a
    # day-long walltime still gets a one-CPU, one-hour, no-GPU, no-module pull; partition/account are kept.
    big = HC.ClusterTarget(name="big", host_alias="h", work_dir="/work", partition="gpu.p", account="acct",
                           walltime="2-00:00:00", cpus_per_task=32, gpus="H100:4",
                           modules=["NAMD/3.0", "CUDA/12"], extra_sbatch_lines=["#SBATCH --qos=normal"])
    req = IP._pull_script(big, "ghcr.io/x/y:tag")
    assert "#SBATCH --time=01:00:00" in req and "2-00:00:00" not in req, req
    assert "--gres" not in req and "--cpus-per-task" not in req, req
    assert "module load" not in req and "module purge" not in req, req
    assert "#SBATCH --partition=gpu.p" in req and "#SBATCH --account=acct" in req and "--qos=normal" in req, req
    assert big.walltime == "2-00:00:00" and big.gpus == "H100:4", "the user's target itself must not change"

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        (root / "work").mkdir()
        target = HC.ClusterTarget(name="rosa", host_alias="rosa", work_dir="/work", pull_method="job")
        client = _FakeSSHClient(root, {
            "sbatch": ("Submitted batch job 123\n", 0),
            "squeue": ("RUNNING\n", 0),
        })
        refs = {"gromacs": "ghcr.io/x/y:tag", "boltz2": "ghcr.io/other:tag"}

        # No container folder at all on a fresh resource: everything is "missing", and that is not an error.
        fresh = IP.scan_remote(client, target, refs)
        assert fresh.error == "", fresh.error
        assert {k: v.state for k, v in fresh.states.items()} == {"gromacs": IP.MISSING, "boltz2": IP.MISSING}

        submit_res = IP.remote_submit(client, target, "ghcr.io/x/y:tag")
        assert submit_res.ok, submit_res.error
        assert submit_res.job_id == "123"
        pushed_dir = root / "work" / "containers" / "ghcr.io_x_y_tag.download"
        assert (pushed_dir / "pull.sh").exists()
        script = (pushed_dir / "pull.sh").read_text()
        assert "export PROTHUB_CONTAINER_DIR=/work/containers" in script
        assert "docker://ghcr.io/x/y:tag" in script
        assert (pushed_dir / ".prothub_pull_job_id").read_text().strip() == "123"

        (pushed_dir / "slurm-123.out").write_text(
            "INFO:    Converting OCI blobs to SIF format\nINFO:    Fetching OCI image...\n")
        status = IP.remote_status(client, target, "ghcr.io/x/y:tag")
        assert status.ok, status.error
        assert status.state == "RUNNING"
        assert status.detail == "INFO:    Fetching OCI image...", status.detail

        # An image never submitted for a pull is "not started", not an error.
        never_pulled = IP.remote_status(client, target, "ghcr.io/other:tag")
        assert never_pulled.ok and never_pulled.state == "not started"

        # Scan: a download in flight is "pulling" (with the last log line), the other is still missing.
        running = IP.scan_remote(client, target, refs)
        assert running.states["gromacs"].state == IP.PULLING, running.states
        assert "Fetching OCI image" in running.states["gromacs"].detail
        assert running.states["boltz2"].state == IP.MISSING

        # The pull finishes and the .sif appears: "ready" wins over the job's own state.
        (root / "work" / "containers" / "ghcr.io_x_y_tag.sif").write_text("sif")
        done = IP.scan_remote(client, target, refs)
        assert done.states["gromacs"].state == IP.READY and done.states["boltz2"].state == IP.MISSING

        # A job that ended without writing the image is a failure the user can retry, with the reason.
        (root / "work" / "containers" / "ghcr.io_x_y_tag.sif").unlink()
        client._responses["squeue"] = ("FAILED\n", 0)
        failed = IP.scan_remote(client, target, refs)
        assert failed.states["gromacs"].state == IP.FAILED, failed.states
        assert "failed" in failed.states["gromacs"].detail.lower()
        client._responses["squeue"] = ("COMPLETED\n", 0)
        no_file = IP.scan_remote(client, target, refs)
        assert no_file.states["gromacs"].state == IP.FAILED and "no image file" in no_file.states["gromacs"].detail
    print("image_pull module OK (sif naming, atomic pull script, container-folder scan: missing/pulling/ready/failed)")


def test_image_pull_login_node() -> None:
    """The default download method: the same pull script, run detached on the login node over SSH, tracked
    by pid + log instead of Slurm."""
    ref = "ghcr.io/x/y:tag"
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        (root / "work").mkdir()
        target = HC.ClusterTarget(name="rosa", host_alias="rosa", work_dir="/work", partition="gpu.p",
                                  gpus="H100:4", modules=["namd/3"])
        assert target.pull_method == IP.METHOD_LOGIN, "login-node pulling is the default method"
        client = _FakeSSHClient(root, {"nohup": ("4242\n", 0), "ps -p": ("bash pull.sh\n", 0)})

        res = IP.remote_submit(client, target, ref)
        assert res.ok and res.job_id == "4242", res
        pull_dir = root / "work" / "containers" / "ghcr.io_x_y_tag.download"
        script = (pull_dir / "pull.sh").read_text()
        # no scheduler preamble, no modules, still the hardened pull
        assert "#SBATCH" not in script and "module " not in script, script
        assert "export PROTHUB_CONTAINER_DIR=/work/containers" in script
        assert f"docker://{ref}" in script and "nice -n 19" in script and "timeout --kill-after=60" in script
        # a real shell parses it
        subprocess.run(["bash", "-n", str(pull_dir / "pull.sh")], check=True)

        # the launch command is detached from the SSH session and returns at once
        launched = [c for c in client.commands if "nohup" in c]
        assert len(launched) == 1
        cmd = launched[0]
        assert "setsid" in cmd and "< /dev/null" in cmd and "> pull.log 2>&1" in cmd and "echo $$ > .prothub_pull_pid" in cmd
        assert "sbatch" not in "".join(client.commands), "no scheduler involved"

        # status: alive while the recorded pid is our pull.sh, failed once it is gone
        (pull_dir / ".prothub_pull_pid").write_text("4242\n")
        (pull_dir / "pull.log").write_text("INFO:    Fetching OCI image...\n")
        status = IP.remote_status(client, target, ref)
        assert status.ok and status.state == "RUNNING" and "Fetching OCI image" in status.detail, status
        client._responses["ps -p"] = ("", 1)
        gone = IP.remote_status(client, target, ref)
        assert gone.ok and gone.state == "FAILED", gone
        client._responses["ps -p"] = ("python other_program.py\n", 0)    # recycled pid
        assert IP.remote_status(client, target, ref).state == "FAILED"

        refs = {"gromacs": ref}
        assert IP.scan_remote(client, target, refs).states["gromacs"].state == IP.FAILED
        client._responses["ps -p"] = ("bash pull.sh\n", 0)
        assert IP.scan_remote(client, target, refs).states["gromacs"].state == IP.PULLING
        (root / "work" / "containers" / "ghcr.io_x_y_tag.sif").write_text("sif")
        assert IP.scan_remote(client, target, refs).states["gromacs"].state == IP.READY

        # a never-started image, and a launch that returned no pid
        assert IP.remote_status(client, target, "ghcr.io/other:tag").state == "not started"
        client._responses["nohup"] = ("", 1, "bash: setsid: command not found")
        bad = IP.remote_submit(client, target, "ghcr.io/other:tag")
        assert not bad.ok and "setsid" in bad.error, bad
    print("image_pull login-node OK (plain hardened script, detached launch, pid+log status)")


def test_run_layout_and_image_delete() -> None:
    """Runs live in <work_dir>/<job kind>/<name>; the kind folder is checked for and created on demand;
    an image's size is reported by the scan and the image can be deleted without touching anything else."""
    assert HC.run_relpath("namd", "test_equi") == "namd/test_equi"
    assert HC.run_leaf("namd/test_equi") == "test_equi" and HC.run_leaf("plain") == "plain"
    assert HC.CONTAINER_DIR_NAME == "containers", "the container folder is a visible folder"
    assert not HC.CONTAINER_DIR_NAME.startswith(".") and not IP.pull_dirname("a/b:c").startswith(".")
    assert HC.CONTAINER_DIR_NAME not in JK.all_keys(), "the container folder must never read as a job kind"

    assert IP.format_size(0) == "0 B" and IP.format_size(420_000_000) == "420 MB"
    assert IP.format_size(1_510_000_000) == "1.5 GB" and IP.format_size(5_590_000_000) == "5.6 GB"

    ref = "ghcr.io/x/y:tag"
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        (root / "work").mkdir()
        client = _FakeSSHClient(root, {})

        # the kind folder is created the first time, found the second time
        first = HPC.ensure_remote_dir(client, "/work/gromacs")
        assert first.ok and first.created and (root / "work" / "gromacs").is_dir(), first
        again = HPC.ensure_remote_dir(client, "/work/gromacs")
        assert again.ok and not again.created, again

        # scan: a ready image reports its size
        cdir = root / "work" / "containers"
        cdir.mkdir()
        (cdir / "ghcr.io_x_y_tag.sif").write_bytes(b"x" * 1234)
        target = HC.ClusterTarget(name="rosa", host_alias="rosa", work_dir="/work")
        scan = IP.scan_remote(client, target, {"gromacs": ref})
        assert scan.states["gromacs"].state == IP.READY and scan.states["gromacs"].size == 1234, scan.states

        # remote delete: exactly the image and its download folder, nothing else in the container folder
        res = IP.delete_image(client, target, ref)
        assert res.ok, res.error
        removals = [c for c in client.commands if c.startswith("rm -rf")]
        assert removals == ["rm -rf /work/containers/ghcr.io_x_y_tag.sif",
                            "rm -rf /work/containers/ghcr.io_x_y_tag.download"], removals

        # a resource with no work directory is refused outright
        refused = IP.delete_image(client, HC.ClusterTarget(name="n", host_alias="n"), ref)
        assert not refused.ok and "work directory" in refused.error

    with tempfile.TemporaryDirectory() as td:
        local = HC.ClusterTarget(name="local", host_alias="", is_local=True, work_dir=td)
        cdir = Path(td) / "containers"
        (cdir / "ghcr.io_x_y_tag.download").mkdir(parents=True)
        (cdir / "ghcr.io_x_y_tag.download" / "local_run.log").write_text("log")
        (cdir / "ghcr.io_x_y_tag.sif").write_bytes(b"x" * 99)
        (cdir / "ghcr.io_other_1.sif").write_bytes(b"keep")
        scan = IP.scan_local(local, {"gromacs": ref})
        assert scan.states["gromacs"].state == IP.READY and scan.states["gromacs"].size == 99
        assert IP.delete_image(None, local, ref).ok
        assert not (cdir / "ghcr.io_x_y_tag.sif").exists() and not (cdir / "ghcr.io_x_y_tag.download").exists()
        assert (cdir / "ghcr.io_other_1.sif").exists(), "other images stay"
        assert IP.delete_image(None, local, ref).ok, "deleting what is already gone is not an error"
    print("run layout + image delete OK (kind/name paths, folder check-or-create, sizes, exact deletes)")


def test_container_folder_scripts_and_local_scan() -> None:
    """The container folder in generated scripts (``~`` must still expand, odd characters must be
    quoted), the generic container job keeping its lazy pull, and the local scan."""
    home = HC.ClusterTarget(name="h", host_alias="h", work_dir="~/runs")
    assert 'export PROTHUB_CONTAINER_DIR="$HOME/runs/containers"' in HC.generate_cluster_script(
        home, lambda *_: "true")
    spaced = HC.ClusterTarget(name="s", host_alias="s", work_dir="/data/my runs")
    assert "export PROTHUB_CONTAINER_DIR='/data/my runs/containers'" in HC.generate_cluster_script(
        spaced, lambda *_: "true")
    no_dir = HC.ClusterTarget(name="n", host_alias="n")
    assert "PROTHUB_CONTAINER_DIR" not in HC.generate_cluster_script(no_dir, lambda *_: "true")

    # the free-typed generic container job still pulls lazily from the registry
    line = CJ.invocation_for(CJ.ContainerJobSpec(image_ref="ghcr.io/x/y:1", command="run"))("single_node", "4")
    assert "docker://ghcr.io/x/y:1" in line and "PROTHUB_CONTAINER_DIR" not in line

    with tempfile.TemporaryDirectory() as td:
        target = HC.ClusterTarget(name="local", host_alias="", is_local=True, work_dir=td)
        refs = {"gromacs": "ghcr.io/x/g:1", "boltz2": "ghcr.io/x/b:1", "namd": "ghcr.io/x/n:1"}
        scan = IP.scan_local(target, refs)
        assert {k: v.state for k, v in scan.states.items()} == {k: IP.MISSING for k in refs}
        cdir = Path(td) / "containers"
        cdir.mkdir()
        (cdir / CJ.sif_name("ghcr.io/x/g:1")).write_text("sif")
        # a running pull is "pulling"; one that left a log but no image is "failed" with its last line
        pull_b = cdir / "ghcr.io_x_b_1.download"
        pull_b.mkdir()
        (pull_b / "local_run.log").write_text("FATAL: pull failed\n")
        pull_n = cdir / "ghcr.io_x_n_1.download"
        pull_n.mkdir()
        (pull_n / "local_run.log").write_text("Fetching OCI image...\n")
        scan = IP.scan_local(target, refs, active={"namd"})
        assert scan.states["gromacs"].state == IP.READY
        assert scan.states["boltz2"].state == IP.FAILED and scan.states["boltz2"].detail == "FATAL: pull failed"
        assert scan.states["namd"].state == IP.PULLING and "Fetching" in scan.states["namd"].detail
    print("container folder scripts + local scan OK (~ expands, quoting, lazy generic job, ready/pulling/failed)")


def test_local_image_pull() -> None:
    """local_submit/local_log_tail against a real local ClusterTarget +
    the real hpc_local.run_local -- exercises an actual subprocess launch,
    not just string-building. Only runs with PROTHUB_TEST_CONTAINER_PULL=1
    and apptainer/singularity on PATH -- same opt-in-only convention as
    test_real_ssh_smoke below: a real pull is a network dependency (hits a
    registry) like SSH is, not a purely local tool like VMD/AmberTools, so
    it must not run just because the local tool happens to be installed.
    Whether the pull itself succeeds depends on the real registry (confirmed
    working for real against Rosa this session, not assumed here) -- this
    only proves local_submit launches a real, trackable process and that
    local_log_tail can read its log back."""
    if not os.environ.get("PROTHUB_TEST_CONTAINER_PULL"):
        print("SKIP: set PROTHUB_TEST_CONTAINER_PULL=1 (with apptainer/singularity "
              "on PATH) to also smoke-test a real container pull")
        return
    if not (shutil.which("apptainer") or shutil.which("singularity")):
        print("SKIP: PROTHUB_TEST_CONTAINER_PULL is set but neither apptainer "
              "nor singularity is on PATH")
        return
    with tempfile.TemporaryDirectory() as td:
        target = HC.ClusterTarget(name="local", host_alias="", is_local=True, work_dir=td)
        res = IP.local_submit(target, "ghcr.io/x/y:tag")
        assert res.ok, res.error
        try:
            res.process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            res.process.kill()
            print("local image pull: pull did not finish within 10s -- killed, not a hang")
        assert (res.dest / "pull.sh").exists()
        tail = IP.local_log_tail(res.dest)
        assert isinstance(tail, str)
    print("local image pull OK (real subprocess launch via hpc_local.run_local)")


def test_delete_remote_dir() -> None:
    ok_client = _FakeClient({"rm -rf": ("", 0)})
    res = HPC.delete_remote_dir(ok_client, "/scratch/user/run1")
    assert res.ok, res.error

    fail_client = _FakeClient({"rm -rf": ("", 1, "rm: cannot remove: Permission denied\n")})
    res2 = HPC.delete_remote_dir(fail_client, "/scratch/user/run1")
    assert not res2.ok and "Permission denied" in res2.error, res2

    assert not HPC.delete_remote_dir(ok_client, "").ok
    assert not HPC.delete_remote_dir(ok_client, "/").ok
    assert not HPC.delete_remote_dir(ok_client, "///").ok
    print("delete_remote_dir OK (exit-code success/failure, refuses empty/root paths)")


def test_real_ssh_smoke() -> None:
    """Only runs against a real host when PROTHUB_TEST_SSH_HOST (a ~/.ssh/config
    alias) is set — otherwise skipped, since this suite must stay runnable
    with no network access. Exercises connect + list_available_modules +
    spider_module against whatever the first discovered module is."""
    host = os.environ.get("PROTHUB_TEST_SSH_HOST")
    if not host:
        print("SKIP: set PROTHUB_TEST_SSH_HOST to a ~/.ssh/config alias to also "
              "smoke-test a real SSH connection + module discovery")
        return
    res = HPC.connect(host)
    assert res.ok, res.error
    try:
        modules = HPC.list_available_modules(res.client)
        assert modules, "no modules discovered on the real host"
        spider = HPC.spider_module(res.client, modules[0])
        assert spider.ok, spider.error
        print(f"real SSH smoke test OK ({host}: {len(modules)} modules, "
              f"spider({modules[0]}) -> {spider.load_order})")
    finally:
        HPC.close(res.client)


def test_real_container_job_pilot() -> None:
    """Real end-to-end pilot for the "container" job kind, against a real
    Apptainer/Singularity + Slurm host -- the concrete proof this session's
    Rosa spike (see container_jobkind.py's own docstring) was pointing
    towards: not just "can I SSH in and run a container by hand", but "does
    ProtHub's own stage -> push -> submit -> poll -> pull pipeline drive a
    real container job correctly, end to end, through the exact same
    hpc_engine.stage_project()/hpc.py code every other job kind uses."

    Only runs when PROTHUB_TEST_SSH_HOST (a ~/.ssh/config alias for a real
    Apptainer/Singularity + Slurm host -- "rosa" for this project) is set;
    otherwise skipped, matching test_real_ssh_smoke's own convention, since
    this suite must stay runnable with no network access and no assumption
    about which real clusters a given machine has credentials for.
    PROTHUB_TEST_SSH_PARTITION optionally names a real partition on that
    host (Rosa's own quick-turnaround one, confirmed directly this session,
    is "rosa_express.p"); left unset, Slurm's own default partition is used.
    """
    host = os.environ.get("PROTHUB_TEST_SSH_HOST")
    if not host:
        print("SKIP: set PROTHUB_TEST_SSH_HOST to a ~/.ssh/config alias for a real "
              "Apptainer/Singularity + Slurm host to also pilot a real container job "
              "(optionally PROTHUB_TEST_SSH_PARTITION too)")
        return

    conn = HPC.connect(host)
    assert conn.ok, conn.error
    client = conn.client
    remote_work_dir = None
    try:
        home = HPC.list_remote_dir(client).path
        assert home, "could not resolve the remote home directory"
        remote_work_dir = f"{home.rstrip('/')}/prothub_container_pilot_test"

        with tempfile.TemporaryDirectory() as td:
            local_dir = Path(td) / "staged"
            project = CJ.ContainerProject(
                name="lolcow-pilot",
                spec=CJ.ContainerJobSpec(image_ref="ghcr.io/apptainer/lolcow:latest",
                                          command="cat /etc/os-release"),
                cluster_target=host,
            )
            target = HC.ClusterTarget(
                name=host, host_alias=host,
                partition=os.environ.get("PROTHUB_TEST_SSH_PARTITION", ""),
                walltime="00:05:00",
            )
            stage_res = HE.stage_project(project, target, local_dir, job_kind="container")
            assert stage_res.ok, stage_res.error

            push_res = HPC.push_directory(client, local_dir, remote_work_dir)
            assert push_res.ok, push_res.error

            submit_res = HPC.submit_job(
                client, remote_work_dir,
                stage_res.cluster_script_path.name, stage_res.workflow_path.name)
            assert submit_res.ok, submit_res.error or submit_res.stderr

            import time
            deadline = time.monotonic() + 120
            status = HPC.job_status(client, submit_res.job_id)
            while status.ok and not status.is_terminal and time.monotonic() < deadline:
                time.sleep(3)
                status = HPC.job_status(client, submit_res.job_id)
            # A job that ages out of squeue before the first poll (this one
            # typically finishes in a few seconds) reports UNKNOWN from
            # job_status's own sacct fallback rather than a real terminal
            # state -- not a failure, just too fast to have ever been caught
            # mid-run; the real proof either way is the pulled output below.
            assert status.ok, status.error

            local_pulled = Path(td) / "pulled"
            pull_res = HPC.pull_directory(client, remote_work_dir, local_pulled)
            assert pull_res.ok, pull_res.error
            out_files = list(local_pulled.glob("slurm-*.out"))
            assert out_files, f"no slurm output file pulled back: {list(local_pulled.rglob('*'))}"
            out_text = out_files[0].read_text()
            assert "Ubuntu" in out_text, out_text
            print(f"real container job pilot OK ({host}: job {submit_res.job_id}, "
                  f"final state {status.state or '(aged out of squeue)'}, "
                  f"real /etc/os-release from inside the container pulled back)")
    finally:
        if remote_work_dir:
            HPC.delete_remote_dir(client, remote_work_dir)
        HPC.close(client)


def test_general_field_groups() -> None:
    """Qt-free sanity check on the categorized settings table: no duplicate
    variable names (would silently shadow a widget in jobs_panel's
    self._general_fields dict), and the "FEP forward"/"FEP backward" UI-only
    stage kinds are never mistaken for real engine kinds (StageSpec.kind must
    stay one of hpc_defaults.STAGE_KINDS — see hpc_project.validate_project)."""
    from prothub.core import hpc_defaults as HD

    seen = set()
    for _label, fields in HD.GENERAL_FIELD_GROUPS:
        for key, _field_label, _default, widget_kind in fields:
            assert key not in seen, f"duplicate GENERAL_FIELD_GROUPS key: {key}"
            seen.add(key)
            assert widget_kind in ("onoff", "text", "float"), (key, widget_kind)
    assert len(seen) > 50, "expected most of the ~60-variable schema to be curated"

    assert "FEP forward" in HD.UI_STAGE_KINDS and "FEP backward" in HD.UI_STAGE_KINDS
    assert "FEP forward" not in HD.STAGE_KINDS and "FEP backward" not in HD.STAGE_KINDS, (
        "UI-only FEP direction labels must never leak into the real engine-kind list")
    assert "FEP" in HD.STAGE_KINDS, "both FEP forward/backward map onto this real engine kind"
    print(f"general field groups OK ({len(seen)} curated variables across "
          f"{len(HD.GENERAL_FIELD_GROUPS)} categories)")


def test_namd_export_and_fep_script_gating() -> None:
    """The NAMD kind's folder export (bare_host): no container, user's own namd3,
    and the fep.tcl gate -- FEP stages block a *run* when fep.tcl isn't shipped
    but only warn (and write README_FEP.txt) on an *export*."""
    td = Path(tempfile.mkdtemp(prefix="prothub_test_namd_export_"))
    for n in ("a.psf", "a.pdb", "p.prm"):
        (td / n).write_text("x")

    def project(stages, bare_host):
        return JobProject(simname="s", psf_path=td / "a.psf", pdb_path=td / "a.pdb",
                          parameter_files=[td / "p.prm"], box_dims=(50.0, 50.0, 50.0),
                          stages=stages, cluster_target="cluster", bare_host=bare_host)

    plain = [StageSpec("minimize", "NONE", 100), StageSpec("NVT", "coordsonly", 100)]
    target = NJ.default_export_target()

    exp = HE.stage_project(project(plain, True), target, td / "export", job_kind="namd")
    assert exp.ok, exp.error
    script = (td / "export/00_Common_Setup/cluster.sh").read_text()
    assert 'export namdexecution="namd3 +p${SLURM_CPUS_PER_TASK}"' in script, script
    assert "apptainer" not in script.lower() and "singularity" not in script.lower(), script
    for rel in ("input/a.psf", "input/a.pdb", "parameters/p.prm", "s.sh",
                "02_Simulation_Setup/00_generate_setup.sh"):
        assert (td / "export" / rel).exists(), rel
    assert not (td / "export/README_FEP.txt").exists()

    run = HE.stage_project(project(plain, False), target, td / "run", job_kind="namd")
    assert run.ok, run.error
    run_script = (td / "run/00_Common_Setup/cluster.sh").read_text()
    assert NJ.NAMD_IMAGE_REF in run_script or "/opt/namd/entrypoint.sh" in run_script, run_script

    orig = NJ.FEP_SCRIPT
    NJ.FEP_SCRIPT = td / "no_such_fep.tcl"
    try:
        fep = [StageSpec("FEP", "coordsonly", 100)]
        problems = NJ._validate(project(fep, False))
        assert any("fep.tcl" in p for p in problems), problems
        assert NJ._validate(project(fep, True)) == []
        fexp = HE.stage_project(project(fep, True), target, td / "fep_export", job_kind="namd")
        assert fexp.ok, fexp.error
        assert any("fep.tcl" in w for w in fexp.warnings), fexp.warnings
        assert "fep.tcl" in (td / "fep_export/README_FEP.txt").read_text()
        assert NJ._validate(project(plain, False)) == []
        NJ.FEP_SCRIPT = td / "fep.tcl"
        (td / "fep.tcl").write_text("x")
        assert NJ._validate(project(fep, False)) == []
    finally:
        NJ.FEP_SCRIPT = orig
    print("NAMD EXPORT + FEP SCRIPT GATING OK")


def main() -> None:
    test_box_dims_from_universe()
    test_workflow_generation()
    test_workflow_per_stage_overrides_placement()
    test_workflow_validation()
    test_cluster_script_generation()
    test_local_cluster_script_generation()
    test_namd_container_invocation()
    test_run_local()
    test_cluster_target_persistence()
    test_stage_project()
    test_container_invocation()
    test_container_cluster_script_generation()
    test_containerized_script_shaping()
    test_container_stage_project()
    test_boltz2_jobkind()
    test_gromacs_jobkind()
    test_general_field_groups()
    test_list_remote_dir_and_pull_directory()
    test_push_pull_round_trip()
    test_push_directory_preserves_permissions()
    test_job_status_parsing()
    test_partition_scan_parsing()
    print(f"paramiko backend available: {HPC.have_ssh_backend()}")
    test_ssh_config_parsing()
    test_submit_job_id_parsing()
    test_module_avail_parsing()
    test_spider_prerequisite_parsing()
    test_spider_module_end_to_end()
    test_spider_search_parsing()
    test_connect_identity_file_override()
    test_write_read_remote_text()
    test_sim_log_selection()
    test_discover_trajectory_files()
    test_job_status_module()
    test_collect_outputs()
    test_boltz2_collect_outputs()
    test_gromacs_collect_outputs()
    test_job_kind_image_ref()
    test_namd_export_and_fep_script_gating()
    test_image_pull_module()
    test_image_pull_login_node()
    test_run_layout_and_image_delete()
    test_container_folder_scripts_and_local_scan()
    test_local_image_pull()
    test_delete_remote_dir()
    test_real_ssh_smoke()
    test_real_container_job_pilot()
    print("\nHPC CORE OK")


if __name__ == "__main__":
    main()
