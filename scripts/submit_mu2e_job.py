#!/usr/bin/env python
# example :
# ---------
#  v001/daqana/scripts/submit_mu2e_job.py --fcl=a.fcl --run=105935 --idsid=vst --calib-ver=v0 --diag_level=10
#
# --run        : run number as it appears in input file names, e.g. --run 125472 selects ...125472_<subrun>.art
# --fcl        : template fcl file
#------------------------------------------------------------------------------
import subprocess, datetime, socket
import sys, argparse, glob, os, shlex, re
import logging

#------------------------------------------------------------------------------
# configure logger
#------------------------------------------------------------------------------
logger = logging.getLogger('submit_mu2e_job')

logger.setLevel(logging.DEBUG)

# File handler
fh = logging.FileHandler('submit_mu2e_job.log', mode='a')
fh.setLevel(logging.INFO)

# Console handler
ch = logging.StreamHandler()
ch.setLevel(logging.INFO)

# Formatter with timestamps
formatter = logging.Formatter('%(asctime)s %(levelname)s %(name)s [%(filename)s:%(lineno)d:%(funcName)s]: %(message)s',
                              datefmt='%Y-%m-%d %H:%M:%S')
fh.setFormatter(formatter)
ch.setFormatter(formatter)

logger.addHandler(fh)
logger.addHandler(ch)

class SubmitJob:

#------------------------------------------------------------------------------
    def parse_parameters(self):
        name = 'parse_parameters'

        logger.info('Starting')
        logger.info(f'sys.argv:{sys.argv}')

        parser = argparse.ArgumentParser()

        parser.add_argument("-b","--book"       , default=""  ,           help="book name")
        parser.add_argument("--calib-ver"       , default=None,           help="calibration version, defaults to v0")
        parser.add_argument("--calib-run"       , default=None,           help="use calibrations keyed on a given run")
        parser.add_argument("-D", "--data-dir"  , default=None,           help="input data directory")
        parser.add_argument("--diag_level"      , type=int, default=0,    help="diagnostic level")
        parser.add_argument("--dry-run"         , action='store_true',    help="print the job setup, create nothing")
        parser.add_argument('-c',"--fcl"        , required=True,          help="template fcl file")
        parser.add_argument('-e',"--first_event", default=None,           help="event ID of the first event to process")
        parser.add_argument('--idsid'           , default=None,           help="input dataset ID")
        parser.add_argument('-n','--nevents'    , type=int, default=None, help="N(events) to process")
        parser.add_argument('--nfiles'          , type=int, default=None, help="N(files) to process")
        parser.add_argument('-f','--files'      , default=None,           help="range N1-N2 of files in the input list to process (1-based, inclusive)")
        parser.add_argument('--nskip'           , type=int, default=None, help="unused")
        parser.add_argument('--odsid'           , default=None,           help="output dataset ID")
        parser.add_argument('-r', '--run', default=None,
                            help="run number or inclusive run range as in input file names, e.g. 125472 or 125470-125575")
        parser.add_argument('-s','--source'     , default=None,           help="input file, as in art")
        parser.add_argument('-S','--Source'     , default=None,           help="input file list, as in art")

        args = parser.parse_args()
        args.run_end = None
        if args.run is not None:
            args.run, args.run_end = self.parse_run_spec(args.run)

        logger.info(f'args.idsid      = {args.idsid}'        )
        logger.info(f'args.diag_level = {args.diag_level}'   )
        logger.info(f'args.calib_ver  = {args.calib_ver}'    )
        logger.info(f'args.calib_run  = {args.calib_run}'    )
        logger.info(f'args.run       = {args.run}'          )
        logger.info(f'args.fcl        = {args.fcl}'          )
        logger.info(f'args.nfiles     = {args.nfiles}'       )
        logger.info(f'args.data_dir   = {args.data_dir}'     )

        logger.info(f'------------------------------------- Done')
        return args

#------------------------------------------------------------------------------
# set up the job directory, the job fcl and the log file, then submit the job
#------------------------------------------------------------------------------
    def run(self,args):
        q = shlex.quote
#------------------------------------------------------------------------------
# check the environment before anything is created
#------------------------------------------------------------------------------
        work_dir  = os.getenv('WORK_DIR')
        source_me = os.path.join(work_dir or '', 'source_me')
        if (not work_dir or not os.path.exists(source_me)):
            # a dry run only prints the setup, so it can go ahead without the environment
            if (not args.dry_run):
                logger.error(f'WORK_DIR={work_dir}: f{source_me} not found, BAIL OUT')
                sys.exit(1)
            logger.warning(f'WORK_DIR={work_dir}: f{source_me} not found, continuing the dry run')

        if (args.calib_ver == 'latest' and (not args.calib_run or not os.getenv('RUNDB_DIR'))):
            logger.error('--calib-ver=latest needs --calib-run and $RUNDB_DIR')
            sys.exit(1)

        empty_events = self.is_empty_events_source(args.fcl)
        if (args.idsid and not empty_events):
            muse_work_dir = os.getenv('MUSE_WORK_DIR')
            if (not muse_work_dir):
                logger.error('--idsid needs $MUSE_WORK_DIR, samdfc/ is a subdirectory of it')
                sys.exit(1)
            # books are subdirectories of samdfc: samdfc/$book/$idsid.files, samdfc/$idsid.files without a book
            samdfc_dir = os.path.join(muse_work_dir, 'samdfc')
            if (args.book):
                samdfc_dir = os.path.join(samdfc_dir, args.book)
            args.Source = os.path.join(samdfc_dir, f'{args.idsid}.files')
#------------------------------------------------------------------------------
# form the input file list, input_dsid and run number come from it
#------------------------------------------------------------------------------
        input_dsid, run_number, file_list = self.resolve_inputs(args, empty_events)
#------------------------------------------------------------------------------
# output directory and job names, absolute paths: the job starts inside WORK_DIR
#------------------------------------------------------------------------------
        fcl_job_stub  = os.path.splitext(os.path.basename(args.fcl))[0];
        # --calib-ver vXXX: the output file names carry rXXX in the fcl stub, see output_fcl_stub
        output_stub   = self.output_fcl_stub(fcl_job_stub, args.calib_ver)
        pid           = os.getpid()
        now           = datetime.datetime.now()
        formatted_now = now.strftime("%Y-%m-%d-%H-%M")
        host          = socket.gethostname()
        # the input dataset ID, when there is one, goes between the date/time stub and the fcl stub
        dsid_stub     = f'{input_dsid}.' if input_dsid else ''
        # the job directory carries the output fcl stub, i.e. the rXXX stub when --calib-ver vXXX is given
        output_dir    = os.path.abspath(f'results/{formatted_now}.{dsid_stub}{output_stub}.{host}.{pid}')
        template_fcl  = os.path.abspath(args.fcl)
        job_fcl       = os.path.join(output_dir, f'{fcl_job_stub}.{pid}.fcl')
        # the log file carries the rrrrrr_ssssss stub of the first input file, if it has one in the standard place
        first_file = file_list.split('\n')[0].strip() if file_list else args.source
        stub       = self.run_subrun_stub(first_file) if first_file else None
        if (first_file and stub is None):
            logger.warning(f'{first_file} has no rrrrrr_ssssss stub, the log file name uses the run number')
        logfile       = f'log.mu2e.{input_dsid}.{output_stub}.{stub or run_number}.log'
#------------------------------------------------------------------------------
# calibrations and overrides, see overrides_cmd
#------------------------------------------------------------------------------
        overrides = self.overrides_cmd(args, template_fcl, input_dsid)
        logger.info(f'overrides_cmd:{overrides}')

        if (args.dry_run):
            logger.info(f'output_dir: {output_dir}')
            if (file_list is not None):
                logger.info(f'input file list:\n{file_list}')
            elif (args.source):
                logger.info(f'input: -s {args.source}')
            return

        os.makedirs(output_dir, exist_ok=True)
#------------------------------------------------------------------------------
# process redefinitions and appends
#------------------------------------------------------------------------------
        self.run_shell(f'{overrides} > {q(job_fcl)}')
        if (args.calib_ver and args.calib_ver != 'latest'):
            # --calib-ver vXXX: the rXXX stub goes into all output names (histograms, ntuples, art files)
            self.add_fcl_stub_to_hist_file(job_fcl, output_stub, all_outputs=True)
        else:
            self.add_fcl_stub_to_hist_file(job_fcl, fcl_job_stub)
        if (input_dsid):
            self.override_output_dsid(job_fcl, input_dsid)
        if (args.run is not None):
            # For a run range, args.run is its low endpoint; for a single run,
            # it is that run. In both cases output files use this run number.
            self.override_output_run(job_fcl, args.run)
        with open(job_fcl, 'a', encoding="utf-8") as f:
            f.write('#----------------------------------------------------------------------\n')
            f.write('#  overrides by submit_mu2e_job.py\n')
            f.write('#----------------------------------------------------------------------\n')
#------------------------------------------------------------------------------
# write the input file list into the output directory
#------------------------------------------------------------------------------
        input_list = None
        if (file_list is not None):
            input_list = os.path.join(output_dir, f'submit_mu2e_job_input.{run_number}.txt')
            with open(input_list, 'w', encoding="utf-8") as f:
                f.write(file_list)
#------------------------------------------------------------------------------
# form the command to execute
#-------v----------------------------------------------------------------------
        cmd  = f'cd {q(work_dir)}; source {q(source_me)};'
        for name in ('.rootrc', 'rootlogon.C'):
            src  = os.path.join(work_dir, name)
            cmd += f' if [ -f {q(src)} ] ; then cp {q(src)} {q(output_dir)}/. ; fi ;'
        cmd += f' cd {q(output_dir)}; mu2e -c {q(job_fcl)}'

        if (input_list):
            cmd += f' -S {q(input_list)}'
        elif (args.source):
            cmd += f' -s {q(args.source)}'

        if (args.first_event): cmd += f' -e {q(args.first_event)}'
        if (args.nevents    ): cmd += f' -n {args.nevents}'

        cmd += f' >> {q(logfile)} 2>&1 &'
#------------------------------------------------------------------------------
# print the command and log it, together with the FCL file, in the log file
#-------v----------------------------------------------------------------------
        logger.info(f'cmd:{cmd}')

        with open(os.path.join(output_dir, logfile), 'w', encoding="utf-8") as log:
            log.write(f'cmd:{cmd}\n')
            log.write('---------------------------------------\n')
            with open(job_fcl, encoding="utf-8") as f:
                log.write(f.read())
            log.write('---------------------------------------\n')
            # Read the generated job FCL so --calib-ver (and other overrides)
            # are reflected in the calibration include pasted into the log.
            self.write_calibration_includes(log, job_fcl)
            if (file_list is not None):
                log.write('input file list:\n' + file_list)
                log.write('---------------------------------------\n')
#------------------------------------------------------------------------------
# execute the command, the shell returns once mu2e is backgrounded,
# so this checks the setup steps only
#------------------------------------------------------------------------------
        self.run_shell(cmd)
        logger.info(f'submitted, log in {os.path.join(output_dir, logfile)}')

#------------------------------------------------------------------------------
# fcl stub used in output file names when --calib-ver is given as vXXX (not 'latest'):
#  - stub ends with _raaa : _raaa is replaced by _rXXX
#  - otherwise            : _rXXX is appended
#------------------------------------------------------------------------------
    def output_fcl_stub(self, fcl_stub, calib_ver):
        if (not calib_ver or calib_ver == 'latest'):
            return fcl_stub
        match = re.fullmatch(r'v?(\d+)', calib_ver)
        if (match is None):
            logger.error(f'--calib-ver {calib_ver}: expected vXXX, e.g. v100')
            sys.exit(1)
        suffix = f'r{match.group(1)}'
        if (re.search(r'_r\d+\Z', fcl_stub)):
            return re.sub(r'_r\d+\Z', f'_{suffix}', fcl_stub)
        return f'{fcl_stub}_{suffix}'

#------------------------------------------------------------------------------
# add the input FCL basename to any configured TFileService output name
#------------------------------------------------------------------------------
    def add_fcl_stub_to_hist_file(self, fcl_path, fcl_stub, all_outputs=False):
        with open(fcl_path, encoding="utf-8") as f:
            text = f.read()

        # all_outputs: also the THistModule ntuples and the art RootOutput files
        key = (r'(?:services\.TFileService\.fileName|[^#\n]*THistModule\.histFileName|'
               r'outputs\.[\w.]+\.fileName)') if all_outputs else r'services\.TFileService\.fileName'
        pattern = re.compile(
            rf'^(\s*{key}\s*:\s*")(.*?)("[^\n]*)$',
            re.MULTILINE)

        def add_stub(match):
            filename = match.group(2)
            if (not filename or filename == '/dev/null'):
                return match.group(0)

            # Mu2e file names have six dot-separated fields:
            # type.user.dsid.job.run_subrun.format.  The FCL basename
            # replaces the job (fourth) field.
            fields = filename.split('.')
            if (len(fields) != 6):
                logger.warning(
                    f'TFileService.fileName is not a six-field Mu2e name; '
                    f'leaving unchanged: {filename}')
                return match.group(0)

            fields[3] = fcl_stub
            updated = '.'.join(fields)
            return match.group(1) + updated + match.group(3)

        text, count = pattern.subn(add_stub, text)
        if (count):
            with open(fcl_path, 'w', encoding="utf-8") as f:
                f.write(text)

    def override_output_dsid(self, fcl_path, input_dsid):
        """Set the dataset-ID (third dot-separated field) on output filenames."""
        # These cover TFileService histograms, THistModule ntuples, and art
        # RootOutput files. Do not touch input source.fileNames or other FCL
        # values that happen to look like filenames.
        output_key = re.compile(
            r'^(\s*(?:services\.TFileService\.fileName|'
            r'[^#\n]*THistModule\.histFileName|'
            r'outputs\.[\w.]+\.fileName)\s*:\s*")([^"]+)("[^\n]*)$',
            re.MULTILINE)

        def replace_dsid(match):
            filename = match.group(2)
            if filename == '/dev/null':
                return match.group(0)

            directory, basename = os.path.split(filename)
            fields = basename.split('.')
            if len(fields) != 6:
                logger.warning(
                    f'Output filename is not a six-field Mu2e name; '
                    f'leaving unchanged: {filename}')
                return match.group(0)

            fields[2] = input_dsid
            updated = os.path.join(directory, '.'.join(fields)) if directory else '.'.join(fields)
            return match.group(1) + updated + match.group(3)

        with open(fcl_path, encoding='utf-8') as f:
            text = f.read()
        updated_text, count = output_key.subn(replace_dsid, text)
        if count:
            with open(fcl_path, 'w', encoding='utf-8') as f:
                f.write(updated_text)

    def override_output_run(self, fcl_path, run_number):
        """Set the run field on standard Mu2e output filenames."""
        output_key = re.compile(
            r'^(\s*(?:services\.TFileService\.fileName|'
            r'[^#\n]*THistModule\.histFileName|'
            r'outputs\.[\w.]+\.fileName)\s*:\s*")([^"]+)("[^\n]*)$',
            re.MULTILINE)

        def replace_run(match):
            filename = match.group(2)
            if filename == '/dev/null':
                return match.group(0)

            directory, basename = os.path.split(filename)
            fields = basename.split('.')
            if len(fields) != 6:
                return match.group(0)
            # Accept both concrete run/subrun values and art's run/subrun
            # format tokens. In range mode, pin the output run to the low
            # endpoint while retaining the subrun (or its format token).
            run_subrun = re.fullmatch(r'(?:\d+|%0?\d*r)_(\d+|%0?\d*s)', fields[4])
            if run_subrun is None:
                return match.group(0)

            fields[4] = f'{int(run_number):06d}_{run_subrun.group(1)}'
            updated = os.path.join(directory, '.'.join(fields)) if directory else '.'.join(fields)
            return match.group(1) + updated + match.group(3)

        with open(fcl_path, encoding='utf-8') as f:
            text = f.read()
        updated_text, count = output_key.subn(replace_run, text)
        if count:
            with open(fcl_path, 'w', encoding='utf-8') as f:
                f.write(updated_text)

    def write_calibration_includes(self, log, input_fcl):
        """Copy referenced latest calibration-set FCL files into the job log."""
        with open(input_fcl, encoding="utf-8") as f:
            text = f.read()

        # Read the generated job FCL, not the template: --calib-ver rewrites
        # the calibration-set basename (e.g. calibration_set_vXXX ->
        # calibration_set_010), so the pasted file must match that override.
        # Accept both legacy v-prefixed and numeric calibration versions.
        # Ignore commented-out directives and search FHICL_FILE_PATH in order.
        include_pattern = re.compile(
            r"^\s*#include\s+[\"'](rundb/latest/calibration_set_(?:v)?[^\"']+\.fcl)[\"']",
            re.MULTILINE)
        include_paths = list(dict.fromkeys(include_pattern.findall(text)))
        if not include_paths:
            return

        search_dirs = os.getenv('FHICL_FILE_PATH', '').split(os.pathsep)
        # RUNDB_DIR is the parent of rundb/ in the submission script's
        # calibration lookup, and may not be listed in FHICL_FILE_PATH.
        rundb_dir = os.getenv('RUNDB_DIR')
        if rundb_dir:
            search_dirs.append(rundb_dir)

        for include_path in include_paths:
            found = next((os.path.join(directory, include_path)
                          for directory in search_dirs
                          if directory and os.path.isfile(os.path.join(directory, include_path))), None)
            log.write(f'Included calibration FCL: {include_path}\n')
            if found is None:
                message = (f'Could not find {include_path} in FHICL_FILE_PATH '
                           f'({os.getenv("FHICL_FILE_PATH", "")})')
                logger.warning(message)
                log.write(message + '\n')
                log.write('---------------------------------------\n')
                continue

            with open(found, encoding="utf-8") as calibration:
                log.write(calibration.read())
            log.write('\n---------------------------------------\n')

    def is_empty_events_source(self, fcl_path):
        with open(fcl_path, encoding="utf-8") as f:
            fcl_text = f.read()
        # Ignore FCL comments so an example or disabled source does not
        # accidentally change how the job is submitted.
        fcl_text = re.sub(r'#.*$', '', fcl_text, flags=re.MULTILINE)
        source = re.search(r'\bsource\s*:\s*\{([^}]*)\}', fcl_text, re.DOTALL)
        return bool(source and re.search(
            r'\bmodule_type\s*:\s*"?EmptyEvent\b"?', source.group(1)))

    def resolve_inputs(self,args,empty_events=False):
        input_dsid = args.idsid
        run_number = args.run if args.run is not None else None

        # EmptyEvent does not consume input files: --idsid is used only for the output
        # file naming, the input file options are ignored and no file list is formed.
        if (empty_events):
            for opt, value in (('--Source', args.Source), ('--source', args.source),
                               ('--files', args.files), ('--nfiles', args.nfiles)):
                if (value):
                    logger.warning(f'{opt} {value} is ignored: the input module is EmptyEvent')
            args.Source = args.source = args.files = args.nfiles = None
            return input_dsid, run_number, None

        if (args.source):
            # single input file: the dataset ID comes from its Mu2e standard name
            dsid_from_file = self.dsid_from_name(args.source)
            if (input_dsid is not None and input_dsid != dsid_from_file):
                logger.error(f'--idsid={input_dsid} does not match the dataset ID {dsid_from_file} of {args.source}')
                sys.exit(1)
            input_dsid = dsid_from_file
            source_run = os.path.basename(args.source).split('.')[4].split('_')[0]
            if (args.run is not None and not self.run_in_range(source_run, args.run, args.run_end)):
                logger.error(f'--run {args.run} does not include the run {source_run} of {args.source}')
                sys.exit(1)
            if (run_number is None):
                run_number = source_run

        if (args.files and not args.Source):
            logger.error('--files needs an input file list (--Source or --idsid)')
            sys.exit(1)

        if (args.Source):
            with open(args.Source, encoding="utf-8") as f:
                lines = [line for line in f.readlines() if not line.startswith('#')]   # '#' lines are comments
            if (args.run is not None):
                lines = [line for line in lines
                         if self.has_run(line, run_number, args.run_end)]
            if (args.files):
                # --files N1-N2: the files numbered N1..N2 among the selected files, counting from 1
                first, last = self.parse_file_range(args.files)
                if (last > len(lines)):
                    logger.error(f'--files {args.files}: only {len(lines)} files selected from {args.Source}')
                    sys.exit(1)
                lines = lines[first-1:last]
            if (not lines):
                logger.error(f'no matching files in input file list {args.Source}')
                sys.exit(1)
            if (input_dsid is None):
                input_dsid = lines[0].split('.')[2]
            if (args.nfiles):
                lines = lines[:args.nfiles]
            return input_dsid, run_number, ''.join(lines)

        if (args.source):
            return input_dsid, run_number, None

        return input_dsid, run_number, self.raw_files(args)

#------------------------------------------------------------------------------
# --files N1-N2: returns (N1, N2), 1-based inclusive
#------------------------------------------------------------------------------
    def parse_run_spec(self, text):
        """Return (first, last) for a single run or an inclusive run range."""
        match = re.fullmatch(r'\s*(\d+)(?:\s*-\s*(\d+))?\s*', text)
        if match is None:
            logger.error(f'--run {text}: expected a run number or inclusive range N1-N2')
            sys.exit(1)

        first = int(match.group(1))
        last = int(match.group(2)) if match.group(2) else first
        if last < first:
            logger.error(f'--run {text}: range end must be >= range start')
            sys.exit(1)
        return first, last

    def run_in_range(self, run, first, last):
        """Whether a filename's run field falls within an inclusive range."""
        try:
            return first <= int(run) <= last
        except (TypeError, ValueError):
            return False

    def parse_file_range(self,text):
        m = re.fullmatch(r'\s*(\d+)\s*-\s*(\d+)\s*', text)
        if (m is None or int(m.group(1)) < 1 or int(m.group(2)) < int(m.group(1))):
            logger.error(f'--files {text}: expected N1-N2 with 1 <= N1 <= N2')
            sys.exit(1)
        return int(m.group(1)), int(m.group(2))

#------------------------------------------------------------------------------
# rrrrrr_ssssss stub (field 4 of a Mu2e standard name), None if the name does not have it
#------------------------------------------------------------------------------
    def run_subrun_stub(self,path):
        # raw files carry a sequencer after the subrun, e.g. 126330_000003-001: it is not part of the stub
        fields = os.path.basename(path).split('.')
        if len(fields) == 6:
            match = re.fullmatch(r'(\d{6}_\d{6})(?:-\d+)?', fields[4])
            if match:
                return match.group(1)
        return None

#------------------------------------------------------------------------------
# Mu2e standard name: type.user.dsid.job.run_subrun.format, returns dsid
#------------------------------------------------------------------------------
    def dsid_from_name(self,path):
        fields = os.path.basename(path).split('.')
        # the run_subrun field may carry a sequencer (raw files: 126335_000001-001), which is ignored
        if (len(fields) != 6 or not re.fullmatch(r'\d+_\d+(?:-\d+)?', fields[4])):
            logger.error(f'{path} is not a Mu2e standard file name (type.user.dsid.job.run_subrun.format)')
            sys.exit(1)
        return fields[2]

#------------------------------------------------------------------------------
# field 4 (0-based) of the dot-separated name contains run_subrun.
# --run is compared to the run field of the name as is.
#------------------------------------------------------------------------------
    def has_run(self,path,run_number,run_end=None):
        fields = os.path.basename(path.strip()).split('.')
        if len(fields) <= 4 or '_' not in fields[4]:
            return False
        run = fields[4].split('_', 1)[0]
        if run_end is None:
            return run == str(run_number)
        return self.run_in_range(run, run_number, run_end)

#------------------------------------------------------------------------------
# list the raw data files of the run
#------------------------------------------------------------------------------
    def raw_files(self,args):
        data_dir = args.data_dir or os.getenv('RAW_DATA_DIR')
        run_number = args.run if args.run is not None else None
        if (not data_dir or run_number is None):
            logger.error('listing raw files needs --run and --data-dir (or $RAW_DATA_DIR)')
            sys.exit(1)

        files = sorted(f for f in glob.glob(os.path.join(data_dir, '*'))
                       if self.has_run(f, run_number, args.run_end))
        if (args.nfiles):
            files = files[:args.nfiles]
        if (not files):
            run_spec = (f'{run_number}-{args.run_end}' if args.run_end != run_number
                        else str(run_number))
            logger.error(f'no raw files for run {run_spec} in {data_dir}')
            sys.exit(1)

        return ''.join(f'{f}\n' for f in files)

#------------------------------------------------------------------------------
# shell pipeline that prints the template fcl with the overrides applied
#------------------------------------------------------------------------------
    def overrides_cmd(self,args,template_fcl,input_dsid):
        q = shlex.quote

        cmd    = f'cat {q(template_fcl)}'
        subdir = f'{args.calib_run[0:3]}000' if args.calib_run else None

        # output ntuple name nts.mu2e.<input dataset ID>.<...>.stn: put the input dataset ID in the name
        with open(template_fcl, encoding="utf-8") as f:
            fcl_text = f.read()
        # Match the fully-qualified key, e.g. physics.analyzers.X.THistModule.histFileName.
        thist_names = re.findall(
            r'^[^#\n]*\bTHistModule\.histFileName\s*:\s*"([^"]*)"',
            fcl_text, re.MULTILINE)
        if (thist_names and not input_dsid):
            logger.error('THistModule.histFileName needs an input dataset ID (--idsid or a standard input file name)')
            sys.exit(1)
        for hist_name in thist_names:
            if not re.fullmatch(r'nts\.mu2e\.[^.]+\..*\.stn', hist_name):
                logger.error(f'THistModule.histFileName is not a standard STNTUPLE name: {hist_name}')
                sys.exit(1)

        if (input_dsid):
            # Matches the value on both simple and fully-qualified histFileName keys.
            cmd += ' | sed -E ' + q(f's|(histFileName *: *"nts\\.mu2e\\.)[^.]+(\\.)|\\1{input_dsid}\\2|')
        else:
            logger.warning('no input dataset ID, histFileName is left unchanged')

        # output ntuple name nts.mu2e.<dataset>.<...>.<run>_<subrun>.stn: put the run number in the name, keep the subrun
        if (args.run is not None):
            with open(template_fcl, encoding="utf-8") as f:
                if (not re.search(r'histFileName.*\.\d+_\d+\.', f.read())):
                    logger.warning('histFileName has no <run>_<subrun> field, the run number is not set in its name')
            run_number = args.run
            cmd += ' | sed -E ' + q(f's|(histFileName.*\\.)[0-9]+_([0-9]+\\.)|\\1{run_number:06d}_\\2|')

        if (args.calib_ver):
            ver = args.calib_ver
            if (ver == 'latest'):
                # read the latest calibration version of the run, it propagates to the file name as 'r100'
                fn = os.path.join(os.getenv('RUNDB_DIR'), 'rundb', subdir, args.calib_run, 'aaa_latest')
                with open(fn, encoding="utf-8") as f:
                    ver = f.readline().strip()
            cmd += ' | sed -E ' + q(f's|(calibration_set_).*(\\.fcl)|\\1{ver}\\2|')

        if (args.calib_run):
            cmd += ' | sed -E ' + q(f's|fcl/calibration_set|{subdir}/{args.calib_run}/calibration_set_{args.calib_run}|')

        if (args.odsid):
            cmd += ' | sed -E ' + q(f's|_odsid_|{args.odsid}|')

        return cmd

#------------------------------------------------------------------------------
# run a shell command, exit if it fails
#------------------------------------------------------------------------------
    def run_shell(self,cmd):
        p = subprocess.run(cmd,
                           executable="/bin/bash",
                           shell=True,
                           capture_output=True,
                           encoding="utf-8")
        if (p.returncode != 0):
            logger.error(f'rc={p.returncode} cmd:{cmd}\n{p.stderr}')
            sys.exit(1)
        return p.stdout

#------------------------------------------------------------------------------
if __name__ == "__main__":

    x    = SubmitJob();
    args = x.parse_parameters();

    x.run(args)
