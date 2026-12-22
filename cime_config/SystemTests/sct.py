"""
Implementation of the CAM single column test.

This is a CAM specific test:
Verifies that single column is working by checking that T and Q
only have round off differences.

(1) 3D
(2) scam

"""

import os
from CIME.SystemTests.system_tests_compare_two import SystemTestsCompareTwo
from CIME.XML.standard_module_setup import *
from CIME.SystemTests.test_utils.user_nl_utils import append_to_user_nl_files
from CIME.test_status import *
from CIME.status import append_testlog


logger = logging.getLogger(__name__)

class SCT(SystemTestsCompareTwo):

    def __init__(self, case):
        SystemTestsCompareTwo.__init__(self, case,
                                       separate_builds = True,
                                       run_two_suffix = 'default',
                                       run_one_description = '3D CAM run',
                                       run_two_description = 'SCAM run')

    def _case_one_setup(self):
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "inithist = 'CAMIOP'")
        if self._case.get_value("CAM_DYCORE") == "se":
            append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "scale_dry_air_mass     = 0.0D0")

        CAM_CONFIG_OPTS = self._case1.get_value("CAM_CONFIG_OPTS")
        self._case.set_value("BFBFLAG","TRUE")

        # PTS_LAT/PTS_LON from a testmod are for case two; case one runs global
        lat, lon = self._case.get_value("PTS_LAT"), self._case.get_value("PTS_LON")
        if float(lat) > -999. and float(lon) > -999.:
            with open(self._scm_column_file(), "w") as f:
                f.write("{} {}\n".format(lat, lon))
            self._case.set_value("PTS_LAT", -999.)
            self._case.set_value("PTS_LON", -999.)

    def _scm_column_file(self):
        return os.path.join(self._case1.get_value("CASEROOT"), "sct_scm_column")



    def _case_two_setup(self):
        case_name = self._case.get_value("CASE")
        RUN_STARTDATE = self._case1.get_value("RUN_STARTDATE")
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "NDENS    = 1,1,1,1,1,1")
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "MFILT    = 1,7,1,1,1,1")
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "nhtfrq   = 1,1,1,1,1,1")
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "fincl2='T','Q','TDIFF','QDIFF','LANDFRAC'")
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "iopfile = '../"+case_name+".cam.h1i."+RUN_STARTDATE+"-00000.nc'")
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "inithist = 'YEARLY'")
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "scm_cambfb_mode                = .true.")
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "scm_use_obs_uv         = .true.")
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "scm_relaxation         = .false.")
        append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "scm_use_3dfrc          = .true.")
        for comp in self._case.get_values("COMP_CLASSES"):
            self._case.set_value("NTASKS_{}".format(comp), 1)
            self._case.set_value("NTHRDS_{}".format(comp), 1)
            self._case.set_value("ROOTPE_{}".format(comp), 0)

        if self._case.get_value("COMP_INTERFACE") == "mct":
            self._case.set_value("PTS_MODE","TRUE")

        self._case.set_value("BFBFLAG","TRUE")

        CAM_CONFIG_OPTS = self._case1.get_value("CAM_CONFIG_OPTS")
        self._case.set_value("CAM_CONFIG_OPTS","{} -scam camfrc ".format(CAM_CONFIG_OPTS))
        if self._case.get_value("CAM_DYCORE") == "se":
            lat, lon = 44.80320177421346, 276.7082039324993
            append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "scale_dry_air_mass     = 0.0D0")
        else:
            append_to_user_nl_files(caseroot = self._get_caseroot(), component = "cam", contents = "ncdata = '../"+case_name+".cam.i."+RUN_STARTDATE+"-00000.nc'")
            lat, lon = -20.0, 140.0
        if os.path.isfile(self._scm_column_file()):
            with open(self._scm_column_file()) as f:
                lat, lon = (float(x) for x in f.read().split())
        self._case.set_value("PTS_LAT",lat)
        self._case.set_value("PTS_LON",lon)
        self._case.set_value("PTS_DOMAINFILE","mesh")

        self._case.set_value("STOP_N",5)
        self._case.case_setup(test_mode=True, reset=True)

    def _component_compare_test(self, suffix1, suffix2,
                                success_change=False,
                                ignore_fieldlist_diffs=False):
        with self._test_status:
            stat,netcdf_filename,err=run_cmd('ls ./run/case2run/*.cam.h1*0000.nc ')
            stat,DIFFs,err=run_cmd('ncdump -ff -p 9,17 -v QDIFF,TDIFF '+netcdf_filename+' | egrep //\.\*DIFF | sed s/^\ \*// | sed s/^0,/0.0,/ | sed s/^0\;/0.0\;/ | sed s/\[,\;\].\*// |  uniq')
            array_of_DIFFs=DIFFs.split("\n")
            answer=max([abs(float(x)) for x in array_of_DIFFs])
            comments="Checking QDIFF,TDIFF in SCAM run."
            append_testlog(comments, self._orig_caseroot)
            # Test for greater than round off changes.
            if answer < 1e-10:
                self._test_status.set_status("{}_{}_{}".format(COMPARE_PHASE, self._run_one_suffix, self._run_two_suffix), TEST_PASS_STATUS)
                comments="QDIFF,TDIFF: PASS"
            else:
                self._test_status.set_status("{}_{}_{}".format(COMPARE_PHASE, self._run_one_suffix, self._run_two_suffix), TEST_FAIL_STATUS)
                comments="QDIFF,TDIFF: Difference greater than round off."
            append_testlog(comments, self._orig_caseroot)

    def _case_two_custom_prerun_action(self):
        """ On NCAR derecho system the mpibind script causes ESMF in the second job to think it is using 128 tasks when it should only use 1
        changing the env variable PBS_SELECT solves this issue
        """
        # the SCAM case starts from case one's initial file
        if self._case2.get_value("CAM_DYCORE") == "se":
            with open(os.path.join(self._case1.get_value("CASEROOT"), "CaseDocs", "atm_in")) as f:
                ncdata = [l.strip() for l in f if l.split("=")[0].strip() == "ncdata"]
            if ncdata:
                append_to_user_nl_files(caseroot = self._case2.get_value("CASEROOT"), component = "cam", contents = ncdata[0])
        machine = self._case2.get_value("MACH")
        if "derecho" in machine:
            os.environ["PBS_SELECT"] = "1:ncpus=1:mpiprocs=1:ompthreads=1:mem=230gb:Qlist=cpu:ngpus=0"
            
                      
