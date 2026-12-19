"""Exercise the archived analysis, matched study and scheduler without a cluster."""

from __future__ import annotations

import gzip
import json
import os
import sys
import unittest
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "independent"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import indexes
import inputs
import outcomes
import panel
import replay
import run
import screen
import screens
from compare import PRIMARY
from support import digest, records, table

from kmersutra import rescore

NAME = "Example alpha"
KEY = "ACG" * 17


def row(*, name: str = NAME) -> dict:
    """Return ten synthetic hits from ten different reads.

    Args:
        name: Display name for the only marker.

    Returns:
        One complete seven-count row.
    """
    return dict(
        sample_id="S",
        species_name=name,
        clade="E",
        n_hits="10",
        n_unique_kmers="1",
        n_positive_sequences="10",
        n_k_values_positive="1",
        best_k="51",
        n_exact_hits="10",
        n_fuzzy_hits="0",
    )


def simulate(*, argv: list, folder: Path, name: str) -> None:
    """Stand in for native executables at their process boundary only.

    Args:
        argv: The actual proposed native command.
        folder: Private stage folder.
        name: Native log prefix.

    Returns:
        None. Write minimal native reports and matched parent records for ten reads.
    """
    (folder / (name + ".command.json")).write_text('{"seconds":1}')
    if name == "build":
        for part in indexes.PRODUCTS[folder.name]:
            if not (folder / part).exists():
                (folder / part).write_text("mock")
        return
    if name == "extract":
        (folder / "shards").mkdir()
        return
    if name == "filter":
        (folder / "filtered.tsv").write_text(
            "sequence_id\tlength\tkraken_taxid\tperseus_taxid\tchosen_rank\n"
            + "".join(f"r{i}\t51\t2\t{0 if i == 0 else 2}\tspecies\n" for i in range(10))
        )
        return
    if name == "krakenuniq":
        text = (
            "%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\tname\n"
            "100\t10\t0\t100\t0\t0\t1\troot\troot\n"
            "100\t10\t10\t100\t0\t0\t2\tspecies\tExample alpha\n"
        )
    else:
        text = "100\t10\t0\tR\t1\troot\n100\t10\t10\tS\t2\tExample alpha\n"
        if argv[argv.index("--confidence") + 1] == "0.00":
            (folder / "parent.kraken").write_text(
                "".join(f"C\tr{i}\t2\t51\t2:17\n" for i in range(10))
            )
    (folder / "report.tsv").write_text(text)


class TestPaper(unittest.TestCase):
    """Use a real candidate subprocess and isolated, non-biological fixtures."""

    def setUp(self) -> None:
        """Prepare one synthetic assembly, a tiny panel and an exact FASTQ."""
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        self.work = self.base / "work"
        self.reads = self.base / "reads.fastq.gz"
        with gzip.open(self.reads, "wt") as out:
            for i in range(10):
                out.write(f"@r{i}\n{KEY}\n+\n{'I' * 51}\n")
        self.panel = self.base / "panel.tsv"
        table(
            path=self.panel,
            rows=[
                dict(
                    kmer=KEY,
                    k=51,
                    panel_type="species_unique",
                    species_name=NAME,
                    clade="E",
                    source_genomes="g",
                    source_contigs="c",
                    example_position=0,
                    evidence_taxid=2,
                    evidence_name=NAME,
                    evidence_rank="species",
                    lineage_taxids=2,
                    source_taxids=2,
                )
            ],
        )
        self.fa = self.base / "test.fna"
        self.fa.write_text(f">example\n{KEY}\n")
        self.genomes = self.base / "genomes.tsv"
        table(
            path=self.genomes,
            rows=[dict(genome_fasta=self.fa, species_name=NAME, taxid=2, clade="E")],
        )
        (self.base / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tspecies\t|\n")
        (self.base / "names.dmp").write_text(
            "1\t|\troot\t|\t\t|\tscientific name\t|\n"
            "2\t|\tExample alpha\t|\t\t|\tscientific name\t|\n"
        )
        self.plan = dict(
            study="atcc",
            nodes=str(self.base / "nodes.dmp"),
            names=str(self.base / "names.dmp"),
            labels=1,
            genomes=str(self.genomes),
            panel=str(self.panel),
            runs=[dict(sample="S", path=str(self.reads), reads=10)],
        )
        self.refs = [
            dict(
                label=NAME,
                species=NAME,
                taxid="2",
                accession="mock",
                path=str(self.fa),
                records=1,
                bases=51,
            )
        ]
        self.args = ["--study", "atcc", "--work", str(self.work)]
        table(
            path=self.base / "atcc_evidence.tsv",
            rows=[dict(sample_id="S", sha256=screens.signature(rows=[row()]))],
        )
        stack = ExitStack()
        self.addCleanup(stack.close)
        stack.enter_context(
            patch.dict(
                os.environ,
                {"USER": "unit", "SLURM_CPUS_PER_TASK": "25", "SLURM_CPUS_ON_NODE": "26"},
            )
        )
        stack.enter_context(patch.object(run, "environments", return_value={}))
        stack.enter_context(patch.object(run, "layout", return_value=self.plan))
        for module in (run, indexes):
            stack.enter_context(patch.object(module, "reference", return_value=self.refs))
        for module in (screen, panel, indexes):
            stack.enter_context(patch.object(module, "execute", side_effect=simulate))
        stack.enter_context(patch.object(screens, "expectations", return_value={NAME}))

    def test_pipeline(self) -> None:
        """Use the real automatic CLI and test archive integrity, sampling and resumption."""
        run.main(argv=[*self.args, "--preflight"])
        self.assertFalse(self.work.exists())
        with patch.object(screens, "HERE", self.base):
            (self.base / "candidate.py").symlink_to(run.HERE / "candidate.py")
            # The subprocess uses the resolved checkout, not the environment's old executable.
            run.main(argv=[*self.args, "--local"])
            run.worker(root=self.work, step="analyse", index=0)
            run.main(argv=[*self.args, "--check"])
            run.main(argv=[*self.args, "--local"])
        text = (self.work / "S/ks/screen_reads.log").read_text()
        self.assertIn("Using exact prefix filter", text)
        with ZipFile(self.work / "results/evidence.zip") as data:
            self.assertIsNone(data.testzip())
            self.assertNotIn(str(self.base), data.read("manifest.json").decode())
            self.assertFalse(
                any("parent.kraken" in n or "decisions.tsv" in n for n in data.namelist())
            )
            audit = json.loads(data.read("S/audit.json"))
            self.assertEqual(audit["ranks"], {"species": 9, "species_taxid_zero": 1})
            self.assertEqual(
                len(json.loads(data.read("manifest.json"))["members"]), len(data.namelist()) - 1
            )
        summary = list(records(path=self.work / "results/reference.tsv"))
        self.assertEqual(
            {r["method"]: r["recovered"] for r in summary},
            dict(KmerSutra="0", Kraken2="1", KrakenUniq="1", Perseus="0"),
        )
        with (
            self.assertRaisesRegex(ValueError, "allocation"),
            patch.dict(os.environ, {"SLURM_CPUS_PER_TASK": "2"}),
        ):
            run.worker(root=self.work, step="analyse", index=0)
        with self.assertRaisesRegex(ValueError, "array index"):
            run.worker(root=self.work, step="analyse", index=3)
        self.reads.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "Input changed"):
            run.worker(root=self.work, step="analyse", index=0)

    def test_scheduler(self) -> None:
        """Verify CPU budget, queue dependencies, job status and active-run protection."""
        with patch.object(
            run.subprocess, "check_output", side_effect=["101;cluster", "102", "103"]
        ) as submit:
            run.main(argv=[*self.args, "--submit", "--parallel", "4"])
        first, second, last = [x.args[0] for x in submit.call_args_list]
        for command in (first, second, last):
            self.assertIn("--account=barton", command)
            self.assertIn("--partition=barton", command)
        self.assertIn("--cpus-per-task=8", second)
        self.assertIn("--dependency=afterok:101", second)
        self.assertIn("--array=0-0%1", second)
        self.assertIn("--dependency=afterok:102", last)
        self.assertIn("--cpus-per-task=1", last)
        (self.work / "logs/KP_build_101_0.err").write_text("fixture")
        with (
            patch.object(run.subprocess, "check_output", return_value="101\n"),
            patch.object(run.subprocess, "run"),
            self.assertRaisesRegex(ValueError, "active"),
        ):
            run.main(argv=[*self.args, "--submit"])
        with self.assertRaisesRegex(ValueError, "changed"):
            run.write_once(path=self.work / "request.json", data={})

    def test_layout_and_inputs(self) -> None:
        """Do not accept a truncated reference list or a wrong study."""
        for design in inputs.STUDIES:
            kwargs = dict(
                project=self.base,
                databases=self.base,
                panel=self.panel,
                genomes=self.genomes,
                taxonomy=self.base,
                reads=self.reads,
                study=design,
                depths=False,
            )
            plan = inputs.layout(**kwargs)
            self.assertEqual(plan["study"], design)
            with self.assertRaisesRegex(ValueError, "original genomes"):
                inputs.reference(plan=plan)
            with patch.object(inputs, "required", side_effect=lambda *, path: path):
                paths = inputs.layout(
                    project=self.base, databases=self.base, study=design, depths=design == "atcc"
                )
            self.assertEqual(len(paths["runs"]), 13 if design == "atcc" else 1)
            self.assertEqual(len(inputs.expectations(study=design)), 20 if design == "atcc" else 10)
        with self.assertRaises(ValueError):
            inputs.layout(study="bad", project=self.base, databases=self.base, depths=True)
        with self.assertRaises(FileNotFoundError):
            inputs.required(path=self.work)
        with self.assertRaises(ValueError):
            run.configure(threads=25)
        with self.assertRaisesRegex(ValueError, "expected 11"):
            screens.count_input(path=self.reads, total=11)
        with gzip.open(self.reads, "wt") as data:
            data.write("@r\nA\n+\n!!\n")
        with self.assertRaisesRegex(ValueError, "FASTQ"):
            screens.count_input(path=self.reads, total=1)

    def test_invalid_taxonomy_and_references(self) -> None:
        """Fail before indexing a non-species or malformed assembly."""
        for bad in ("1", "3"):
            with self.assertRaises(ValueError):
                indexes.lineages(
                    nodes=self.base / "nodes.dmp",
                    names=self.base / "names.dmp",
                    dest=self.base,
                    taxa={bad},
                )
        self.work.mkdir()
        self.refs[0]["bases"] = 50
        with self.assertRaisesRegex(ValueError, "reference size"):
            indexes.prepare(plan=self.plan, folder=self.work)

    def test_thresholds(self) -> None:
        """Check inclusive cut-offs, collapsed labels, absent samples and unassessed truth."""
        support = dict.fromkeys(outcomes.READ_COLUMNS, 10)
        support.update(species=NAME, krakenuniq_distinct=99)
        choices = outcomes.classifiers(support=[support])
        self.assertEqual(choices["Perseus", PRIMARY["Perseus"]], {NAME})
        self.assertFalse(choices["KrakenUniq", PRIMARY["KrakenUniq"]])
        with self.assertRaises(ValueError):
            outcomes.classifiers(support=[support, support])
        support["perseus_species_reads"] = -1
        with self.assertRaises(ValueError):
            outcomes.classifiers(support=[support])
        for expected in (None, set(), {NAME}):
            data = outcomes.score(group="pcr", sample_id="P", expected=expected, calls=choices)
            summary = outcomes.summarise(rows=data)
            self.assertEqual(summary[0]["unassessed"], int(expected is None))
            self.assertEqual(summary[0]["exact_set"], "")
        with self.assertRaises(ValueError):
            outcomes.summarise(rows=data + data)
        with self.assertRaises(ValueError):
            outcomes.score(
                group="missing", sample_id="x", expected=set(), calls=choices, missing=True
            )
        labels = [row(), row(name="Example alpha 2")]
        sample = replay.panels(rows=labels, size=2)["S"]
        calls = outcomes.reports(sample=sample, aliases={r["species_name"]: NAME for r in labels})
        self.assertNotIn(("KmerSutra", "genus_review"), calls)
        with self.assertRaises(ValueError):
            outcomes.reports(sample=sample, aliases={})
        with self.assertRaises(ValueError):
            replay.panels(rows=labels, size=1)
        with self.assertRaises(ValueError):
            replay.panels(rows=[dict(row(), n_hits="1.2")], size=1)
        self.assertIsInstance(sample, rescore.Sample)

    def test_replay(self) -> None:
        """Exercise the supplement parser and refuse changed files before publishing."""
        archive = self.base / "supplement.zip"
        with ZipFile(archive, "w") as data:
            data.writestr("data/fake.tsv", "abc\nxyz\n")
        with ZipFile(archive) as data:
            self.assertEqual(replay.member(archive=data, suffix="fake.tsv"), [{"abc": "xyz"}])
        args = [
            "--supplement",
            str(archive),
            "--v7",
            str(archive),
            "--pcr",
            str(archive),
            "--recovery",
            str(self.base),
            "--out-dir",
            str(self.work),
        ]
        with self.assertRaisesRegex(ValueError, "archived"):
            replay.main(argv=args)
        with (
            patch.object(replay, "INPUTS", dict.fromkeys(replay.INPUTS, digest(path=archive))),
            patch.object(replay, "internal", return_value=[]),
            patch.object(replay, "public", return_value=[]),
        ):
            with self.assertRaisesRegex(ValueError, "Empty"):
                replay.main(argv=args)
        self.assertFalse(self.work.exists())

    def test_reference_manifests(self) -> None:
        """Exercise the actual public metadata and rejection of a wrong panel or inventory."""
        refs = list(records(path=inputs.HERE / "atcc_reference.tsv"))
        self.assertEqual(len(refs), 475)
        self.assertEqual(sum(int(r["sequence_record_count"]) for r in refs), 30582)
        self.assertEqual(sum(int(r["sequence_base_count"]) for r in refs), 3013755662)
        data = [
            dict(r, genome_fasta=r["assembly_accession"] + "_genomic.fna", clade="E") for r in refs
        ]
        for item in data:
            (self.base / item["genome_fasta"]).touch()
            (self.base / item["genome_fasta"]).write_text(">example\nA\n")
        data[0]["assembly_accession"] = ""
        table(path=self.genomes, rows=data)
        with self.assertRaisesRegex(ValueError, "frozen"):
            inputs.reference(plan=self.plan)
        with patch.object(inputs, "PANEL_SHA", digest(path=self.panel)):
            with patch.object(inputs, "GENOME_SHA", digest(path=self.genomes)):
                results = inputs.reference(plan=self.plan)
            self.assertEqual(len({r["taxid"] for r in results}), 396)
            data[0]["taxid"] = "5"
            table(path=self.genomes, rows=data)
            with (
                patch.object(inputs, "GENOME_SHA", digest(path=self.genomes)),
                self.assertRaisesRegex(ValueError, "Wrong ATCC"),
            ):
                inputs.reference(plan=self.plan)
        plan = dict(self.plan, study="zymo-labels")
        groups = data[:240]
        table(path=self.genomes, rows=groups)
        self.assertEqual(inputs.reference(plan=plan)[0]["species"], "E")
        groups[0]["taxid"] = "NA"
        table(path=self.genomes, rows=groups)
        with self.assertRaisesRegex(ValueError, "Invalid species"):
            inputs.reference(plan=plan)
        groups[0] = groups[1]
        table(path=self.genomes, rows=groups)
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            inputs.reference(plan=plan)

    def test_zymo_panels(self) -> None:
        """Retain different clades of one species before counting organisms once."""
        block = self.base / "screen"
        block.mkdir()
        metadata = self.base / "zymo_labels.tsv"
        table(path=metadata, rows=[dict(species_name=NAME, zymo_species_name=NAME)])
        for study, keys, hits in (
            ("zymo-labels", 1066626, 68408157),
            ("zymo-expanded", 4037004, 83291640),
        ):
            rows = [row()]
            if study == "zymo-expanded":
                rows.append(dict(row(), clade="alternative"))
            sample = rescore.Sample(name="S", evidence=rows)
            _, decisions = rescore.evaluate(sample=sample, profile=outcomes.review.profiles()[0])
            table(path=block / rescore.EVIDENCE, rows=rows)
            table(path=block / rescore.CALLS, rows=decisions)
            plan = dict(self.plan, study=study, labels=len(rows))
            log = block / "screen_reads.log"
            log.write_text(
                f"Panel {keys} unique panel k-mer keys\n"
                "Using exact prefix filter with full marker verification\n"
                f"Screened 10 records and retained {hits} hits\n"
            )
            opts = dict(folder=block, run=plan["runs"][0], plan=plan, inventory=self.refs)
            with patch.object(screens, "HERE", self.base):
                choices, _, audit = screens.checked_screen(**opts)
                self.assertEqual(audit["distinct_names"], 1)
                self.assertEqual(len([k for k in choices if k[1].startswith("historical")]), 3)
                with self.assertRaisesRegex(ValueError, "Unknown panel"):
                    screens.checked_screen(**dict(opts, inventory=[]))
                with self.assertRaisesRegex(ValueError, "Wrong sample"):
                    screens.checked_screen(**dict(opts, plan=dict(plan, labels=0)))
                decisions[0]["call"] = "wrong"
                table(path=block / rescore.CALLS, rows=decisions)
                with self.assertRaisesRegex(ValueError, "primary decisions"):
                    screens.checked_screen(**opts)
                log.write_text(log.read_text().replace(str(hits), "0"))
                with self.assertRaisesRegex(ValueError, "Zymo key"):
                    screens.checked_screen(**opts)
                log.write_text("partial")
                with self.assertRaisesRegex(ValueError, "acceleration"):
                    screens.checked_screen(**opts)

    def test_local_replay(self) -> None:
        """Run both archive readers with fabricated counts and no private library data."""
        archive = self.base / "paper.zip"
        counts = [row(name=f"Example sp{i}") for i in range(44)]
        original = [dict(r, report_layer="not_detected") for r in counts]
        pcr = self.base / "pcr.tsv.gz"
        scratch = self.base / "temp.tsv"
        table(path=scratch, rows=original)
        pcr.write_bytes(gzip.compress(scratch.read_bytes()))
        public_id = sorted(replay.reproduce.V7)[0]
        other_id = sorted(replay.reproduce.SINGLE)[0]
        public = rescore.Sample(name=public_id, evidence=[dict(row(), sample_id=public_id)])
        other = rescore.Sample(name=other_id, evidence=[dict(row(), sample_id=other_id)])
        table(
            path=self.base / "truth.tsv",
            rows=[dict(sample_id=s, species_name=NAME) for s in (public_id, other_id)],
        )
        support = dict.fromkeys(outcomes.READ_COLUMNS, 0)
        support.update(
            sample=public_id,
            species=NAME,
            expected=1,
            main_Kraken2=0,
            main_KrakenUniq=0,
            main_Perseus=0,
        )
        targets = sorted(inputs.expectations(study="zymo-labels"))
        features = [
            dict(
                row(name=f"Example sp{i}"),
                sample_id="ERR5396170",
                zymo_species_name=targets[i % 10],
            )
            for i in range(216)
        ]
        status = dict(
            sample_id="S",
            is_negative="False",
            is_shuffled_control="False",
            expected_targets="Example sp0",
            screen_status="ok",
        )
        tables = {
            "final_kmersutra_evidence_long.tsv.gz": counts,
            "final_kmersutra_detection_calls_long.tsv.gz": [
                dict(r, is_positive_call="True") for r in counts
            ],
            "final_sample_status.tsv": [
                status,
                dict(status, sample_id="B", screen_status="missing_calls"),
                dict(status, sample_id="C", is_negative="True", is_shuffled_control="True"),
            ],
            "dundee_real_reads_v2_20260810.pcr_truth.tsv": [
                dict(sample_id="S", pcr_species="Example sp1", include_in_primary_comparison="true")
            ],
            "external_zymo_feature_table.tsv.gz": features,
            "species.tsv": [support],
        }
        tables["final_kmersutra_evidence_long.tsv.gz"] = counts + [
            dict(r, sample_id="C") for r in counts
        ]
        with ZipFile(archive, "w") as file:
            for name, values in tables.items():
                table(path=scratch, rows=values)
                data = scratch.read_bytes()
                file.writestr(name, gzip.compress(data) if name.endswith(".gz") else data)
        args = [
            "--supplement",
            str(archive),
            "--v7",
            str(archive),
            "--pcr",
            str(pcr),
            "--recovery",
            str(self.base),
            "--out-dir",
            str(self.work),
        ]
        fingerprints = dict(
            supplement=digest(path=archive), v7=digest(path=archive), pcr=digest(path=pcr)
        )
        with (
            patch.object(replay, "INPUTS", fingerprints),
            patch.object(replay.reproduce, "check_files"),
            patch.object(
                rescore, "load_source", side_effect=[([public, other], ""), ([public], "")]
            ),
        ):
            replay.main(argv=args)
        summary = list(records(path=self.work / "reference.tsv"))
        spike = next(r for r in summary if r["group"] == "spike_positive")
        self.assertEqual(
            (spike["expected"], spike["missing"], spike["lost_vs_archive"]), ("2", "1", "1")
        )
        self.assertTrue(any(r["method"] == "Perseus" for r in summary))
        with self.assertRaises(FileExistsError):
            replay.main(argv=args)

    def test_damaged_workspace(self) -> None:
        """Fail closed on changed plans, code, counts, reference tables and truth scopes."""
        with patch.object(screens, "HERE", self.base):
            (self.base / "candidate.py").symlink_to(run.HERE / "candidate.py")
            run.main(argv=[*self.args, "--local"])
            plan_path = self.work / "plan.json"
            plan = json.loads(plan_path.read_text())
            sample = plan["runs"][0]
            with self.assertRaisesRegex(ValueError, "Read archive"):
                screens.analyse(root=self.work, run=dict(sample, sha256="bad"), plan=plan)
            with (
                self.assertRaisesRegex(ValueError, "absent"),
                patch.object(screens, "expectations", return_value={"Other"}),
            ):
                screens.analyse(root=self.work, run=sample, plan=plan)
            with self.assertRaisesRegex(ValueError, "input changed"):
                screens.analyse(root=self.work, run=sample, plan=dict(plan, panel_sha256="bad"))
            with (
                self.assertRaisesRegex(ValueError, "Source or environment"),
                patch.object(run, "code_hashes", return_value={}),
            ):
                run.worker(root=self.work, step="report", index=0)
            table(path=self.base / "atcc_evidence.tsv", rows=[dict(sample_id="S", sha256="bad")])
            with self.assertRaisesRegex(ValueError, "seven counts"):
                screens.analyse(root=self.work, run=sample, plan=plan)
            path = self.work / "shared/inventory.tsv"
            path.write_text("bad")
            with self.assertRaisesRegex(ValueError, "inventory"):
                indexes.build(root=self.work, plan=plan, verify=True)
            with self.assertRaisesRegex(ValueError, "inventory"):
                run.package(root=self.work, plan=plan)
            plan_path.write_text(json.dumps(dict(plan, labels=3)))
            with self.assertRaisesRegex(ValueError, "submission disagree"):
                run.worker(root=self.work, step="report", index=0)
            with self.assertRaisesRegex(ValueError, "Mismatched"):
                run.package(root=self.work, plan=plan)

    def test_bad_reference_rows(self) -> None:
        """Protect the assembly mapping, contig structure and taxonomy names."""
        self.work.mkdir()
        with self.assertRaisesRegex(ValueError, "ten biological"):
            indexes.prepare(plan=dict(self.plan, study="zymo-labels"), folder=self.work)
        self.refs.append(dict(self.refs[0], species="Other"))
        with self.assertRaisesRegex(ValueError, "Inconsistent"):
            indexes.prepare(plan=self.plan, folder=self.work)
        self.refs.pop()
        for value in (">a\n>b\nA\n", "\nA\n", ">b\n1\n"):
            self.fa.write_text(value)
            with self.assertRaisesRegex(ValueError, "Empty record|Malformed"):
                indexes.prepare(plan=self.plan, folder=self.work)
        (self.base / "names.dmp").write_text("3|unused||scientific name|\n")
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            indexes.prepare(plan=self.plan, folder=self.work)
        with self.assertRaisesRegex(ValueError, "Unknown database"):
            indexes.index(root=self.work, kind="unknown", threads=1)

    def test_submission_guards(self) -> None:
        """Check target ownership, stage selection and malformed scheduler replies."""
        with self.assertRaisesRegex(ValueError, "study"):
            run.main(argv=["--work", str(self.work), "--preflight"])
        with self.assertRaisesRegex(ValueError, "outside"):
            run.main(argv=[*self.args, "--work", str(run.REPO), "--preflight"])
        with self.assertRaises(FileExistsError):
            run.main(argv=[*self.args, "--work", str(self.base), "--preflight"])
        with (
            patch.object(run, "worker") as step,
            patch.dict(os.environ, {"SLURM_ARRAY_TASK_ID": "2"}),
        ):
            run.main(argv=[*self.args, "--stage", "analyse"])
            step.assert_called_once_with(root=self.work, step="analyse", index=2)
        with (
            patch.object(run.subprocess, "check_output", return_value="bad"),
            self.assertRaisesRegex(ValueError, "Slurm response"),
        ):
            run.main(argv=[*self.args, "--submit"])
        self.assertEqual(run.status(root=self.work), [])
        orig = self.base / "atcc_msa1003_heldout_v1/kraken2_matched_475genomes_v1/taxonomy"
        orig.mkdir(parents=True)
        for name in ("nodes.dmp", "names.dmp"):
            (orig / name).write_text("dummy")
        result = inputs.layout(
            project=self.base,
            databases=self.base,
            study="atcc",
            depths=False,
            reads=self.reads,
            panel=self.panel,
            genomes=self.genomes,
        )
        self.assertEqual(result["nodes"], str(orig / "nodes.dmp"))
