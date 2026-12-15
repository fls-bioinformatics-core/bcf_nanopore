#!/usr/bin/env python3
#
#     qc/pipeline.py: QC pipeline for Nanopore data
#     Copyright (C) University of Manchester 2026 Peter Briggs
#

"""
Implements a QC pipeline including NanoPlot and FastqScreen
for Oxford Nanopore PromethION data.

Provides the following classes:

- NanoporeQC: pipeline for Nanopore QC
"""


import os
import shutil
import tempfile
from .tasks import MakeDirs
from .tasks import GetFastqs
from .tasks import GetReadCounts
from .tasks import FilterFastqs
from .tasks import MergeFastqs
from .tasks import FastqScreen
from .tasks import NanoPlot
from .tasks import MultiQC
from .tasks import Report
from auto_process_ngs.pipeliner import Pipeline
from auto_process_ngs.pipeliner import PipelineFailure


class NanoporeQC(Pipeline):
    """
    Pipeline for running QC on Nanopore data

    Arguments:
        modules (list): list of QC modules to execute
    """
    def __init__(self, modules=["nanoplot", "fastq_screen"]):
        # Initialise the pipeline superclass
        Pipeline.__init__(self, name="NanoporeQC")
        # Define parameters
        self.add_param("fastqs", type=list)
        self.add_param("nthreads", type=int)
        self.add_param("fastq_subset", type=int)
        self.add_param("fastq_screen_conf_file", type=str)
        self.add_param("read_counts_out_dir", type=str)
        self.add_param("filter_fastqs_min_reads", type=int)
        self.add_param("fastq_screen_out_dir", type=str)
        self.add_param("nanoplot_out_dir", type=str)
        self.add_param("project_dir", type=str)
        self.add_param("out_dir", type=str)

        # Define runners
        self.add_runner("fastq_screen")
        self.add_runner("nanoplot")

        # Add tasks to the pipeline
        make_dirs = MakeDirs(
            "Create output directories",
            self.params.out_dir)
        self.add_task(make_dirs)

        get_fastqs = GetFastqs(
            "Fetch Fastqs",
            self.params.fastqs)
        self.add_task(get_fastqs)

        get_read_counts = GetReadCounts(
            "Get read counts by flowcell and barcode",
            get_fastqs.output.fastqs,
            make_dirs.output.read_counts)
        self.add_task(get_read_counts)
        self.params["read_counts_out_dir"] = \
            get_read_counts.output.out_dir

        filter_fastqs = FilterFastqs(
            "Filter Fastqs on minimum number of reads",
            get_fastqs.output.fastqs,
            get_read_counts.output.counts,
            min_reads=self.params.filter_fastqs_min_reads)
        self.add_task(filter_fastqs)

        merge_fastqs = MergeFastqs(
            "Merge Fastqs across flow cells and barcodes",
            filter_fastqs.output.fastqs,
            make_dirs.output.merged_fastqs)
        self.add_task(merge_fastqs)

        multiqc = MultiQC(
            "Run MultiQC",
            self.params.out_dir)
        self.add_task(multiqc)

        make_report = Report(
            "Make HTML report",
            self.params.out_dir,
            project_dir=self.params.project_dir)
        self.add_task(make_report, requires=(multiqc,))

        reporting_tasks = [get_read_counts]

        if "fastq_screen" in modules:
            run_fastq_screen = FastqScreen(
                "Run FastqScreen",
                merge_fastqs.output.fastqs,
                make_dirs.output.fastq_screen,
                self.params.fastq_screen_conf_file,
                subset=self.params.fastq_subset,
                nthreads=self.params.nthreads,
                aligner="minimap2",
                aligner_opts="-x map-ont")
            self.add_task(run_fastq_screen,
                          runner=self.runners["fastq_screen"])
            self.params["fastq_screen_out_dir"] = \
                run_fastq_screen.output.out_dir
            reporting_tasks.append(run_fastq_screen)

        if "nanoplot" in modules:
            run_nanoplot = NanoPlot(
                "Run Nanoplot",
                filter_fastqs.output.fastqs,
                make_dirs.output.nanoplot,
                nthreads=self.params.nthreads
            )
            self.add_task(run_nanoplot,
                          runner=self.runners["nanoplot"])
            self.params["nanoplot_out_dir"] = \
                run_nanoplot.output.out_dir
            reporting_tasks.append(run_nanoplot)

        if reporting_tasks:
            for task in [multiqc, make_report]:
                task.requires(*reporting_tasks)

    def run(self, fastqs, fastq_screen_conf_file, out_dir,
            nthreads=None, project_dir=None, filter_fastqs_min_reads=None,
            working_dir=None, enable_conda=False, conda=None,
            conda_env_dir=None, runners=None, default_runner=None,
            poll_interval=None, max_jobs=1, max_slots=None):
        """
        Run the pipeline
        """
        # Working directory
        clean_up_on_completion = False
        if working_dir is None:
            working_dir = tempfile.mkdtemp(prefix="__nanoporeqc.",
                                           suffix=".tmp",
                                           dir=os.getcwd())
            clean_up_on_completion = True
        working_dir = os.path.abspath(working_dir)
        if not os.path.exists(working_dir):
            os.mkdir(working_dir)
        # Job runners
        if runners is None:
            runners = {}
        status = Pipeline.run(
            self,
            working_dir=working_dir,
            params={
                "project_dir": project_dir,
                "fastqs": fastqs,
                "fastq_screen_conf_file": fastq_screen_conf_file,
                "out_dir": out_dir,
                "nthreads": nthreads,
                "filter_fastqs_min_reads": (filter_fastqs_min_reads
                                            if filter_fastqs_min_reads else 1000),
            },
            max_jobs=max_jobs,
            max_slots=max_slots,
            poll_interval=poll_interval,
            enable_conda=enable_conda,
            conda=conda,
            conda_env_dir=conda_env_dir,
            runners=runners,
            default_runner=default_runner,
            verbose=False,
            exit_on_failure=PipelineFailure.DEFERRED)
        # Clean up working dir
        if status == 0 and clean_up_on_completion:
            shutil.rmtree(working_dir)
        return status
