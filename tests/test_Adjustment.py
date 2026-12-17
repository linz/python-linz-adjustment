# Imports to support python 3 compatibility


import sys
import numpy as np
import datetime as dt
import os.path
import io

basedir=os.path.dirname(os.path.abspath(__file__))
libdir=os.path.join(os.path.dirname(basedir),"LINZ")
sys.path.insert(0,basedir)
sys.path.insert(0,libdir)

import fileunittest
from Geodetic import Station, Network, Adjustment
from createobs import HA, AZ, SD, ZD, LV, GB, GX, Traverse

class AdjustmentTestCase(fileunittest.TestCase):
    def offsetStation(self, st, denu):
        st.setXYZ(st.xyz() + st.enu().T.dot(denu))

    def runAdjustment(
        self, test, adj, checkListing=True, checkGeoid=False, outputfiles={}
    ):
        global basedir
        basepath = basedir
        outputfile = io.StringIO()
        try:
            adj.setOutputFile(outputfile)
            adj.run()
        finally:
            output = outputfile.getvalue()
            outputfile.close()
            output = output.replace(basedir, "")
        if checkListing:
            self.check(test + ": Output", output)
        # Clean directory references
        for o in adj.observations:
            for obs in o.obsvalues:
                if "source" in obs.attributes:
                    obs.attributes["source"] = obs.attributes["source"].replace(
                        basedir, ""
                    )
        self.check(test + ": Obs", adj.observations)
        for s in adj.stations.stations():
            self.check(test + ": Station {0} coordinates".format(s.code()), s.llh())
            if checkGeoid:
                grav = list(s.xieta())
                grav.append(s.geoidHeight())
                self.check(test + ": Station {0} geoid".format(s.code()), grav)
        # Output files
        for f in sorted(outputfiles):
            filename = outputfiles[f]
            try:
                with open(filename) as opf:
                    filedata = opf.read()
                    filedata = filedata.replace("\r", "")
            except:
                filedata = "missing"
            try:
                if os.path.exists(filename):
                    os.remove(filename)
            except:
                pass
            self.check(test + ": Output file " + f, filedata)

    def outputFilePath(self, filename):
        global basedir
        outdir = os.path.join(basedir, "outputfiles")
        if not os.path.isdir(outdir):
            os.makedirs(outdir)
        return os.path.join(outdir, filename)

    def test_001_basic_offset(self):
        """
        Simple offset bearing, distance, zenith distance
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.35, -44.82, 20.0))
        obs = []
        obs.append(AZ(st1, st2))
        obs.append(SD(st1, st2))
        obs.append(ZD(st1, st2))
        obs.append(LV(st1, st2))
        self.offsetStation(st2, [0.5, 1.0, -0.3])
        net = Network.Network()
        net.addStation(st1)
        net.addStation(st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1")
        adj.setConfig("refraction_coefficient", "0.0")
        self.runAdjustment("Test 1", adj)

    def test_002_gx(self):
        """
        Simple XYZ observation
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        obs = []
        obs.append(GX(st1))
        self.offsetStation(st1, [0.5, 1.0, -0.3])
        net = Network.Network()
        net.addStation(st1)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        self.runAdjustment("Test 2", adj)

    def test_003_gb(self):
        """
        Simple DXYZ observation
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.35, -44.82, 20.0))
        obs = []
        obs.append(GB(st1, st2))
        self.offsetStation(st2, [0.5, 1.0, -0.3])
        net = Network.Network()
        net.addStation(st1)
        net.addStation(st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1")
        adj.setConfig("refraction_coefficient", "0.0")
        self.runAdjustment("Test 3", adj)

    def test_004_ha(self):
        """
        Simple offset bearing, distance, zenith distance
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.035, -44.982, 20.0))
        st3 = Station.Station("ST3", llh=(171.012, -44.972, 20.0))
        obs = []
        obs.append(HA(st2, [st1, st3]))
        obs.append(SD(st1, st2))
        obs.append(ZD(st1, st2))
        self.offsetStation(st2, [0.5, 1.0, -0.3])
        net = Network.Network()
        net.addStation(st1)
        net.addStation(st2)
        net.addStation(st3)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1")
        adj.setConfig("fix", "ST3")
        adj.setConfig("refraction_coefficient", "0.0")
        self.runAdjustment("Test 4", adj)

    def test_005_basic_offset(self):
        """
        With station heights
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.35, -44.82, 20.0))
        obs = []
        obs.append(AZ(st1, st2, insthgt=2.5, trgthgt=4.1))
        obs.append(SD(st1, st2, insthgt=2.5, trgthgt=-4.1))
        obs.append(ZD(st1, st2, insthgt=-2.5, trgthgt=4.1))
        obs.append(LV(st1, st2, insthgt=-2.5, trgthgt=-4.1))
        self.offsetStation(st2, [0.5, 1.0, -0.3])
        net = Network.Network()
        net.addStation(st1)
        net.addStation(st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1")
        adj.setConfig("refraction_coefficient", "0.0")
        self.runAdjustment("Test 5", adj)

    def test_006_snx_gz_file_type(self):
        """
        Compressed SINEX files are read with the SINEX reader
        """
        from unittest import mock
        from Geodetic import SinexObsFile

        adj = Adjustment.Adjustment()
        for filename in ("test.snx", "test.SNX", "test.snx.gz"):
            with mock.patch.object(SinexObsFile, "read", return_value=[]) as read:
                adj.observationSourceIterator(filename)
                read.assert_called_once_with(filename)

    def test_007_debug_station_offsets(self):
        """
        Debug output of station coordinate changes
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.35, -44.82, 20.0))
        obs = [GB(st1, st2)]
        self.offsetStation(st2, [0.5, 1.0, -0.3])
        net = Network.Network()
        net.addStation(st1, st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1")
        adj.setConfig("debug_station_offsets", "true")
        self.runAdjustment("Test 7", adj)

    def test_008_options_from_adjustment(self):
        """
        Adjustment options can be copied from another adjustment
        """
        adj1 = Adjustment.Adjustment()
        adj1.setConfig("refraction_coefficient", "0.1")
        adj2 = Adjustment.Adjustment(options=adj1.options)
        self.assertEqual(adj2.options.refractionCoefficient, 0.1)

    def test_009_network_csv_extra_data(self):
        """
        Write network CSV with extra data columns
        """
        net = Network.Network()
        net.addStation(
            Station.Station("ST1", llh=(171.0, -45.0, 10.0)),
            Station.Station("ST2", llh=(171.35, -44.82, 20.0)),
        )
        csvfile = self.outputFilePath("test_009.csv")
        net.writeCsv(csvfile, geodetic=True, extradata={"ST2": {"order": "1"}})
        with open(csvfile) as f:
            rows = [line.rstrip().split(",") for line in f]
        os.remove(csvfile)
        self.assertEqual(rows[0][-1], "order")
        self.assertEqual([r[-1] for r in rows[1:]], ["", "1"])

    def test_010_clean_missing_stations(self):
        """
        Remove observations to stations without coordinates
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.35, -44.82, 20.0))
        st3 = Station.Station("ST3", llh=(171.2, -44.9, 15.0))
        obs = [SD(st1, st2), SD(st1, st3), LV(st3, st2)]
        net = Network.Network()
        net.addStation(st1, st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs)
        self.assertEqual(adj.missingStationList(clean=True), [(False, "ST3")])
        remaining = [(v.inststn, v.trgtstn) for o in adj.observations for v in o.obsvalues]
        self.assertEqual(remaining, [("ST1", "ST2")])
        self.assertEqual(adj.missingStationList(clean=True), [])

    def test_011_error_not_hidden_by_output(self):
        """
        An adjustment error is not replaced by an error writing outputs
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.35, -44.82, 20.0))
        net = Network.Network()
        net.addStation(st1, st2)
        obs = [SD(st1, st2)]
        adj = Adjustment.Adjustment(stations=net, observations=obs)
        adj.setOutputFile(io.StringIO())
        adj.setConfig("sinex_output_file", self.outputFilePath("test_011.snx"))
        adj.setConfig("sinex_site_id", "NOMARK NOMK A NOMARK Missing mark")
        with self.assertRaises(Adjustment.SingularityError):
            adj.run()

    def test_012_no_shared_defaults(self):
        """
        Adjustments and observation values do not share default containers
        """
        from Geodetic.Observation import ObservationValue

        adj1 = Adjustment.Adjustment()
        adj2 = Adjustment.Adjustment()
        self.assertIsNot(adj1.stations, adj2.stations)
        self.assertIsNot(adj1.observations, adj2.observations)
        v1 = ObservationValue("ST1", "ST2", 1.0)
        v2 = ObservationValue("ST1", "ST2", 1.0)
        v1.attributes["setup"] = "A"
        self.assertEqual(v2.attributes, {})

    def test_050_output_coords(self):
        """
        With station heights
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.001, -44.995, 20.0))
        obs = []
        obs.append(AZ(st1, st2, 0.0015))
        obs.append(SD(st1, st2, 0.005))
        obs.append(LV(st1, st2, 0.025))
        net = Network.Network()
        net.addStation(st1)
        net.addStation(st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1")
        adj.setConfig("refraction_coefficient", "0.0")
        cfname = self.outputFilePath("test50_coords.csv")
        adj.setConfig("output_coordinate_file", cfname)
        self.runAdjustment("Test 50", adj, outputfiles={"coords": cfname})

    def test_051_output_coord_offsets(self):
        """
        Output offset
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.001, -44.995, 20.0))
        obs = []
        obs.append(AZ(st1, st2, 0.0015))
        obs.append(SD(st1, st2, 0.005))
        obs.append(LV(st1, st2, 0.025))
        self.offsetStation(st2, [0.5, 1.0, -0.3])
        net = Network.Network()
        net.addStation(st1)
        net.addStation(st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1")
        adj.setConfig("refraction_coefficient", "0.0")
        cfname = self.outputFilePath("test53_coords.csv")
        adj.setConfig("output_coordinate_file", cfname + " offsets")
        self.runAdjustment("Test 51", adj, outputfiles={"coords": cfname})

    def test_052_output_coord_covar(self):
        """
        Output covariance
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.001, -44.995, 20.0))
        obs = []
        obs.append(AZ(st1, st2, 0.0015))
        obs.append(SD(st1, st2, 0.005))
        obs.append(LV(st1, st2, 0.025))
        net = Network.Network()
        net.addStation(st1)
        net.addStation(st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1")
        adj.setConfig("refraction_coefficient", "0.0")
        cfname = self.outputFilePath("test51_coords.csv")
        adj.setConfig("output_coordinate_file", cfname + " covariances")
        self.runAdjustment("Test 52", adj, outputfiles={"coords": cfname})

    def test_053_output_coord_ellipse(self):
        """
        Output ellipses
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.001, -44.995, 20.0))
        obs = []
        obs.append(AZ(st1, st2, 0.0015))
        obs.append(SD(st1, st2, 0.005))
        obs.append(LV(st1, st2, 0.025))
        net = Network.Network()
        net.addStation(st1)
        net.addStation(st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1")
        adj.setConfig("refraction_coefficient", "0.0")
        cfname = self.outputFilePath("test52_coords.csv")
        adj.setConfig("output_coordinate_file", cfname + " ellipses")
        self.runAdjustment("Test 53", adj, outputfiles={"coords": cfname})

    def test_060_float_station(self):
        """
        Float station
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        obs = []
        obs.append(GX(st1, error=0.5))
        # self.offsetStation(st1,[0.5,1.0,-0.3])
        net = Network.Network()
        net.addStation(st1)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("float", "0.05 0.10 ST1")
        adj.setConfig("debug_observation_equations", "yes")
        adj.setConfig("debug_float_stations", "yes")
        cfname = self.outputFilePath("test60_coords.csv")
        adj.setConfig("output_coordinate_file", cfname + " ellipses")
        self.runAdjustment("Test 60", adj, outputfiles={"coords": cfname})

    def test_061_float_station(self):
        """
        Float station
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        obs = []
        obs.append(GX(st1, error=0.05))
        self.offsetStation(st1, [10.0, 1.0, 20.0])
        net = Network.Network()
        net.addStation(st1)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("float", "0.05 0.10 ST1")
        adj.setConfig("debug_observation_equations", "yes")
        adj.setConfig("debug_float_stations", "yes")
        cfname = self.outputFilePath("test61_coords.csv")
        adj.setConfig("output_coordinate_file", cfname + " offsets")
        self.runAdjustment("Test 61", adj, outputfiles={"coords": cfname})

    def levellingRun(self, adjustENU=False):
        """
        Levelling run ST1 -> TP1 -> TP2 -> ST2 with ST1 and ST2 fixed and the
        intermediate marks horizontally fixed.  TP1 and TP2 start with
        horizontal and vertical errors, of which only the vertical are corrected.
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        tp1 = Station.Station("TP1", llh=(171.001, -45.0005, 12.0))
        tp2 = Station.Station("TP2", llh=(171.002, -45.001, 11.0))
        st2 = Station.Station("ST2", llh=(171.003, -45.0015, 14.0))
        obs = []
        obs.append(LV(st1, tp1))
        obs.append(LV(tp1, tp2))
        obs.append(LV(tp2, st2))
        self.offsetStation(tp1, [0.5, 1.0, -0.3])
        self.offsetStation(tp2, [-0.4, 0.2, 0.25])
        net = Network.Network()
        for st in (st1, tp1, tp2, st2):
            net.addStation(st)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1 ST2")
        adj.setConfig("fix_horizontal", "re:TP\\d")
        adj.setConfig("refraction_coefficient", "0.0")
        if adjustENU:
            adj.setConfig("adjust_enu", "yes")
        return adj, tp1, tp2

    def test_065_fix_horizontal(self):
        """
        Fix horizontal coordinates - adjust height only
        """
        adj, tp1, tp2 = self.levellingRun()
        start = {st.code(): st.llh() for st in (tp1, tp2)}
        self.runAdjustment("Test 65", adj)
        self.assertEqual(adj.nparam, 2)
        for st in (tp1, tp2):
            llh0 = start[st.code()]
            llh = st.llh()
            self.assertAlmostEqual(llh[0], llh0[0], places=10)
            self.assertAlmostEqual(llh[1], llh0[1], places=10)
        self.assertAlmostEqual(tp1.llh()[2], 12.0, places=4)
        self.assertAlmostEqual(tp2.llh()[2], 11.0, places=4)
        cvr = adj.stationENUCovariance("TP1")
        self.assertAlmostEqual(cvr[0, 0], 0.0, places=12)
        self.assertAlmostEqual(cvr[1, 1], 0.0, places=12)
        self.assertGreater(cvr[2, 2], 0.0)

    def test_066_fix_horizontal_enu(self):
        """
        Fix horizontal coordinates with adjust_enu
        """
        adj, tp1, tp2 = self.levellingRun(adjustENU=True)
        self.runAdjustment("Test 66", adj, checkListing=False)
        self.assertEqual(adj.nparam, 2)
        self.assertAlmostEqual(tp1.llh()[2], 12.0, places=4)
        self.assertAlmostEqual(tp2.llh()[2], 11.0, places=4)

    def test_067_fix_horizontal_gx(self):
        """
        Fix horizontal coordinates with a three component (GX) observation,
        and check that output horizontal errors are finite and zero
        """
        for adjustENU in (False, True):
            st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
            tp1 = Station.Station("TP1", llh=(171.001, -45.0005, 12.0))
            obs = [LV(st1, tp1), GX(tp1, error=0.01)]
            self.offsetStation(tp1, [0.0, 0.0, 0.2])
            net = Network.Network()
            net.addStation(st1)
            net.addStation(tp1)
            adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
            adj.setConfig("fix", "ST1")
            adj.setConfig("fix_horizontal", "TP1")
            adj.setConfig("refraction_coefficient", "0.0")
            if adjustENU:
                adj.setConfig("adjust_enu", "yes")
            cfname = self.outputFilePath("test67_coords.csv")
            adj.setConfig("output_coordinate_file", cfname + " covariances")
            self.runAdjustment(
                "Test 67" + (" enu" if adjustENU else ""),
                adj,
                checkListing=False,
                outputfiles={"coords": cfname},
            )
            self.assertEqual(adj.nparam, 1)
            self.assertAlmostEqual(tp1.llh()[2], 12.0, places=6)
            stderr = np.sqrt(adj.stationENUCovariance("TP1").diagonal())
            self.assertTrue(np.all(np.isfinite(stderr)))
            self.assertAlmostEqual(stderr[0], 0.0, places=10)
            self.assertAlmostEqual(stderr[1], 0.0, places=10)
            self.assertGreater(stderr[2], 0.0)

    def levellingPathAdjustment(self, viaIntermediate):
        """
        Levelling network for test_068.  F is fixed, A, B (and T) are
        horizontally fixed.  Observations are F->A, a direct A->B with a
        different value (for redundancy), and either a single A->B levelling
        run or the same run split into A->T and T->B.

        Returns the adjustment, and the height difference B-A and its variance
        from the adjustment.
        """
        from Geodetic.Observation import Observation, ObservationValue

        d1, s1 = 1.2345, 0.0020
        d2, s2 = -0.4321, 0.0030
        dab, sab = 0.8050, 0.0025
        dfa, sfa = 2.0, 0.0010

        def lv(f, t, value, error):
            return Observation("LV", obsvalue=ObservationValue(f, t, value, error))

        stations = [
            Station.Station("F", llh=(171.0, -45.0, 10.0)),
            Station.Station("A", llh=(171.001, -45.0005, 11.0)),
            Station.Station("B", llh=(171.003, -45.0015, 13.0)),
        ]
        obs = [lv("F", "A", dfa, sfa), lv("A", "B", dab, sab)]
        if viaIntermediate:
            stations.append(Station.Station("T", llh=(171.002, -45.001, 15.0)))
            obs.append(lv("A", "T", d1, s1))
            obs.append(lv("T", "B", d2, s2))
        else:
            obs.append(lv("A", "B", d1 + d2, np.hypot(s1, s2)))
        net = Network.Network()
        for st in stations:
            net.addStation(st)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setOutputFile(io.StringIO())
        adj.setConfig("fix", "F")
        adj.setConfig("fix_horizontal", "A B T")
        adj.setConfig("refraction_coefficient", "0.0")
        adj.run()

        hdiff = net.get("B").llh()[2] - net.get("A").llh()[2]
        cvr = adj.covariance()
        pa = adj.coordParamMapping["A"][0][0]
        pb = adj.coordParamMapping["B"][0][0]
        hvar = cvr[pa, pa] + cvr[pb, pb] - 2.0 * cvr[pa, pb]

        # Expected: weighted mean of the levelling run and the direct obs
        w1 = 1.0 / (s1 * s1 + s2 * s2)
        w2 = 1.0 / (sab * sab)
        expected = ((d1 + d2) * w1 + dab * w2) / (w1 + w2)
        expectedVar = 1.0 / (w1 + w2)
        return adj, hdiff, hvar, expected, expectedVar

    def test_068_fix_horizontal_intermediate_equivalence(self):
        """
        A levelling run through a horizontally fixed intermediate mark with no
        other observations gives the same endpoint height difference and
        variance as a single observation with the summed variance.
        """
        adj1, hdiff1, hvar1, expected, expectedVar = self.levellingPathAdjustment(
            False
        )
        adj2, hdiff2, hvar2, _, _ = self.levellingPathAdjustment(True)

        self.assertEqual(adj1.nparam, 2)
        self.assertEqual(adj2.nparam, 3)
        self.assertEqual(adj1.nobs - adj1.nparam, adj2.nobs - adj2.nparam)

        self.assertAlmostEqual(hdiff1, expected, places=8)
        self.assertAlmostEqual(hdiff2, expected, places=8)
        self.assertAlmostEqual(hdiff1, hdiff2, places=8)

        self.assertAlmostEqual(hvar1 / expectedVar, 1.0, places=8)
        self.assertAlmostEqual(hvar2 / expectedVar, 1.0, places=8)
        self.assertAlmostEqual(hvar1 / hvar2, 1.0, places=8)

        self.assertAlmostEqual(adj1.ssr / adj2.ssr, 1.0, places=6)

    def floatLevellingAdjustment(self, floatStation):
        """
        Levelling between fixed A and horizontally fixed B, with B either
        floated or given an equivalent extra LV observation from A at its
        input height.  Returns the adjustment and the height and height
        variance of B.
        """
        from Geodetic.Observation import Observation, ObservationValue

        def lv(value, error):
            return Observation("LV", obsvalue=ObservationValue("A", "B", value, error))

        hfloat, vfloat = 0.01, 0.02
        ha, hb = 10.0, 12.0
        net = Network.Network()
        net.addStation(Station.Station("A", llh=(171.0, -45.0, ha)))
        net.addStation(Station.Station("B", llh=(171.001, -45.0005, hb)))
        obs = [lv(2.003, 0.002), lv(1.999, 0.003)]
        if not floatStation:
            obs.append(lv(hb - ha, vfloat))
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setOutputFile(io.StringIO())
        adj.setConfig("fix", "A")
        adj.setConfig("fix_horizontal", "B")
        if floatStation:
            adj.setConfig("float", "{0} {1} B".format(hfloat, vfloat))
        adj.setConfig("refraction_coefficient", "0.0")
        adj.run()
        pb = adj.coordParamMapping["B"][0][0]
        return adj, net.get("B").llh()[2], adj.covariance()[pb, pb]

    def test_069_fix_horizontal_float(self):
        """
        Floating a horizontally fixed station only floats its height: it is
        equivalent to an LV observation from a fixed station at the input
        height, and adds one observation, not three.
        """
        adj1, hb1, var1 = self.floatLevellingAdjustment(True)
        adj2, hb2, var2 = self.floatLevellingAdjustment(False)
        self.assertEqual(adj1.nparam, 1)
        self.assertEqual(adj1.nobs, 3)
        self.assertEqual(adj1.nobs, adj2.nobs)
        self.assertAlmostEqual(hb1, hb2, places=8)
        self.assertAlmostEqual(var1 / var2, 1.0, places=8)
        self.assertAlmostEqual(adj1.ssr / adj2.ssr, 1.0, places=6)

    def test_069b_fix_horizontal_requires_coordinate(self):
        """
        A horizontally fixed station must have an input coordinate, not one
        calculated by the station locator.
        """
        from Geodetic.StationLocatorPlugin import StationLocatorPlugin

        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.35, -44.82, 20.0))
        obs = [AZ(st1, st2), SD(st1, st2), ZD(st1, st2)]
        net = Network.Network()
        net.addStation(st1)
        adj = Adjustment.Adjustment(
            stations=net, observations=obs, verbose=True, plugins=[StationLocatorPlugin]
        )
        adj.setOutputFile(io.StringIO())
        adj.setConfig("fix", "ST1")
        adj.setConfig("fix_horizontal", "ST2")
        adj.setConfig("calculate_missing_stations", "yes")
        adj.setConfig("refraction_coefficient", "0.0")
        with self.assertRaisesRegex(
            Adjustment.MissingStationError, "must have input coordinates: ST2"
        ):
            adj.run()

    def test_070_reject_obs(self):
        """
        Reject observation
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.0, -45.001, 20.0))
        st3 = Station.Station("ST3", llh=(171.001, -45.0, 15.0))
        st4 = Station.Station("ST4", llh=(171.001, -45.001, 80.0))
        obs = []
        obs.append(SD(st1, st2, obsdate=dt.datetime(2015, 2, 3, 14, 28, 20)))
        obs.append(SD(st1, st3))
        obs.append(SD(st2, st3, obsdate=dt.datetime(2007, 4, 1, 8, 58, 23)))
        obs.append(SD(st2, st1))
        obs.append(SD(st2, st4))
        obs.append(SD(st3, st4))
        obs.append(HA(st3, [st1, st2, st4]))
        obs.append(HA(st4, [st1, st2]))
        net = Network.Network()
        net.addStation(st1)
        net.addStation(st2)
        net.addStation(st3)
        net.addStation(st4)

        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "*")
        cfname = self.outputFilePath("test70_residuals.csv")
        adj.setConfig("residual_csv_file", cfname)
        adj.setConfig("reject_observations", "inststn=ST1")
        adj.setConfig("reject_observations", "trgtstn=re:ST[34] type=HA")
        self.runAdjustment("Test 70", adj, outputfiles={"obs": cfname})

    def test_071_reweight_obs(self):
        """
        Reweight observation
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.0, -45.001, 20.0))
        st3 = Station.Station("ST3", llh=(171.001, -45.0, 15.0))
        st4 = Station.Station("ST4", llh=(171.001, -45.001, 80.0))
        obs = []
        obs.append(SD(st1, st2))
        obs.append(SD(st1, st3))
        obs.append(SD(st2, st3))
        obs.append(SD(st2, st1))
        obs.append(SD(st2, st4))
        obs.append(SD(st3, st4))
        obs.append(HA(st3, [st1, st2, st4]))
        obs.append(HA(st4, [st1, st2]))
        net = Network.Network()
        net.addStation(st1)
        net.addStation(st2)
        net.addStation(st3)
        net.addStation(st4)

        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "*")
        cfname = self.outputFilePath("test71_residuals.csv")
        adj.setConfig("residual_csv_file", cfname)
        adj.setConfig("reweight_observations", "2.0 inststn=ST1")
        adj.setConfig("reweight_observations", "3 trgtstn=re:ST[34] type=HA")
        self.runAdjustment("Test 71", adj, outputfiles={"obs": cfname})

    def test_075_recode_obs(self):
        """
        Recode observation
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.0, -45.001, 20.0))
        st3 = Station.Station("ST3", llh=(171.001, -45.0, 15.0))
        st4 = Station.Station("ST4", llh=(171.001, -45.001, 80.0))
        st1r = Station.Station("AB1", llh=(171.0, -45.0, 10.0))
        st2r = Station.Station("AB2", llh=(171.0, -45.001, 20.0))
        st3r = Station.Station("SX3", llh=(171.001, -45.0, 15.0))
        st4r = Station.Station("SX4", llh=(171.001, -45.001, 80.0))
        st5r = Station.Station("AB3", llh=(171.0, -45.0, 10.0))
        obs = []
        obs.append(SD(st1, st2))
        obs.append(SD(st1, st3))
        obs.append(SD(st2, st3))
        obs.append(SD(st2, st1))
        obs.append(SD(st2, st4))
        obs.append(SD(st3, st4))
        obs.append(HA(st3, [st1, st2, st4]))
        obs.append(HA(st4, [st1, st2]))
        net = Network.Network()
        net.addStation(st1r)
        net.addStation(st2r)
        net.addStation(st3r)
        net.addStation(st4r)
        net.addStation(st5r)

        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "*")
        cfname = self.outputFilePath("test75_residuals.csv")
        adj.setConfig("residual_csv_file", cfname)
        adj.setConfig("recode_observations", "ST1 AB3 inststn=ST1 trgtstn=ST3")
        adj.setConfig("recode_observations", r"re:ST([12]) AB\1")
        adj.setConfig("recode_observations", r"re:ST([34]) SX\1")
        self.runAdjustment("Test 75", adj, outputfiles={"obs": cfname})

    def test_100_locator_plugin(self):
        """
        Station locator plugin
        """
        from Geodetic.StationLocatorPlugin import StationLocatorPlugin

        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.35, -44.82, 20.0))
        obs = []
        obs.append(AZ(st1, st2))
        obs.append(SD(st1, st2))
        obs.append(ZD(st1, st2))
        self.offsetStation(st2, [0.5, 1.0, -0.3])
        net = Network.Network()
        net.addStation(st1)
        adj = Adjustment.Adjustment(
            stations=net, observations=obs, verbose=True, plugins=[StationLocatorPlugin]
        )
        adj.setConfig("fix", "ST1")
        adj.setConfig("calculate_missing_stations", "yes")
        adj.setConfig("debug_calculate_missing_stations", "yes")
        adj.setConfig("refraction_coefficient", "0.0")
        self.runAdjustment("Test 100", adj)

    def test_101_locator_plugin_config_load(self):
        """
        Station locator plugin via configuration
        """
        from Geodetic.StationLocatorPlugin import StationLocatorPlugin

        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.35, -44.82, 20.0))
        obs = []
        obs.append(AZ(st1, st2))
        obs.append(SD(st1, st2))
        obs.append(ZD(st1, st2))
        self.offsetStation(st2, [0.5, 1.0, -0.3])
        net = Network.Network()
        net.addStation(st1)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("use_plugin", "station_locator_plugin")
        adj.setConfig("fix", "ST1")
        adj.setConfig("calculate_missing_stations", "yes")
        adj.setConfig("debug_calculate_missing_stations", "yes")
        adj.setConfig("refraction_coefficient", "0.0")
        self.runAdjustment("Test 101", adj)

    def test_150_geoid_plugin_config_load(self):
        """
        Local geoid plugin via configuration
        """
        from Geodetic.StationLocatorPlugin import StationLocatorPlugin

        st1 = Station.Station("ST1", llh=(171.0, -45.0, 100.0))
        st2 = Station.Station("ST2", llh=(171.05, -45.0, 100.0))
        st3 = Station.Station("ST3", llh=(171.0, -44.93, 100.0))
        st4 = Station.Station("ST4", llh=(171.0, -44.80, 100.0))
        obs = Traverse([st1, st2, st3, st4])
        net = Network.Network()
        net.addStation(st1, st2, st3, st4)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("use_plugin", "local_geoid_model_plugin")
        adj.setConfig("fix", "ST1 ST2 ST3 ST4")
        adj.setConfig("local_geoid", "ST1 25.6 30.0 -45.0 15000")
        adj.setConfig("refraction_coefficient", "0.0")
        self.runAdjustment("Test 150", adj, checkListing=True, checkGeoid=True)

    def test_200_csv_attribute(self):
        """
        Read CSV file attributes
        """
        global basedir
        df = os.path.join(basedir, "data", "testadj1.csv")
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.35, -44.82, 20.0))
        net = Network.Network()
        net.addStation(st1, st2)
        adj = Adjustment.Adjustment(stations=net, verbose=True)
        adj.setConfig("data_file", '"' + df + '" attributes=eqpt,setup')
        adj.setConfig("fix", "ST1 ST2")
        adj.loadDataFiles()
        i = 0
        for o in adj.observations:
            for v in o.obsvalues:
                i += 1
                self.check(
                    "Test 200: Observation " + str(i) + " attributes:",
                    [v.attributes.get("eqpt"), v.attributes.get("setup")],
                )

    def test_250_setup_height_calcs(self):
        """
        Height setup calculator
        """
        global basedir
        df = os.path.join(basedir, "data", "testadj1.csv")
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=[171.0024646771, -45.000160237, 15.9343333328])
        net = Network.Network()
        net.addStation(st1, st2)
        adj = Adjustment.Adjustment(stations=net, verbose=True)
        adj.setConfig("data_file", '"' + df + '" attributes=eqpt,setup')
        adj.setConfig("fix", "ST1")
        adj.setConfig("use_plugin", "setup_height_plugin")
        adj.setConfig("calculate_setup_heights", "true")
        adj.setConfig("inst_trgt_setup_attributes", "none setup")
        adj.setConfig("valid_setup_regex", "[A-Z]")
        adj.setConfig("fix_setup_height", "A 0.25")
        adj.setConfig("debug_observation_equations", "true")
        self.runAdjustment("Test 250", adj, checkListing=True)

    def test_251_setup_height_re(self):
        """
        Height setup calculator
        """
        global basedir
        df = os.path.join(basedir, "data", "testadj1.csv")
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=[171.0024646771, -45.000160237, 15.9343333328])
        net = Network.Network()
        net.addStation(st1, st2)
        adj = Adjustment.Adjustment(stations=net, verbose=True)
        adj.setConfig("data_file", '"' + df + '" attributes=eqpt,setup')
        adj.setConfig("fix", "ST1")
        adj.setConfig("use_plugin", "setup_height_plugin")
        adj.setConfig("calculate_setup_heights", "true")
        adj.setConfig("inst_trgt_setup_attributes", "none setup")
        adj.setConfig("valid_setup_regex", "[A-Z]")
        adj.setConfig("fix_setup_height", "re:[AB] 0.25")
        adj.setConfig("debug_observation_equations", "true")
        self.runAdjustment("Test 251", adj, checkListing=True)

    def test_252_setup_height_float(self):
        """
        Height setup calculator
        """
        global basedir
        df = os.path.join(basedir, "data", "testadj1.csv")
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=[171.0024646771, -45.000160237, 15.9343333328])
        net = Network.Network()
        net.addStation(st1, st2)
        adj = Adjustment.Adjustment(stations=net, verbose=True)
        adj.setConfig("data_file", '"' + df + '" attributes=eqpt,setup')
        adj.setConfig("fix", "ST1")
        adj.setConfig("use_plugin", "setup_height_plugin")
        adj.setConfig("calculate_setup_heights", "true")
        adj.setConfig("inst_trgt_setup_attributes", "none setup")
        adj.setConfig("valid_setup_regex", "[A-Z]")
        adj.setConfig("fix_setup_height", "A 0.25")
        adj.setConfig("float_setup_height", "B 0.75 0.0025")
        adj.setConfig("debug_observation_equations", "true")
        self.runAdjustment("Test 252", adj, checkListing=True)

    def test_253_setup_height_gb(self):
        """
        Setup height estimated from a GB (3 component) observation
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.002, -45.001, 15.0))
        obs = [GB(st1, st2), GB(st1, st2, trgthgt=0.5)]
        obs[1].obsvalues[0].trgthgt = 0.0
        obs[1].obsvalues[0].attributes = {"setup": "B"}
        net = Network.Network()
        net.addStation(st1, st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1")
        adj.setConfig("use_plugin", "setup_height_plugin")
        adj.setConfig("calculate_setup_heights", "true")
        adj.setConfig("inst_trgt_setup_attributes", "none setup")
        self.runAdjustment("Test 253", adj)

    def test_254_setup_height_shared(self):
        """
        Setup height used at both the instrument and target of one observation
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.2, -45.1, 15.0))
        hgt = 0.3
        error = 0.001
        obs = [SD(st1, st2, error=error, insthgt=hgt, trgthgt=hgt)]
        v = obs[0].obsvalues[0]
        v.insthgt = 0.0
        v.trgthgt = 0.0
        v.attributes = {"isetup": "S", "tsetup": "S"}
        net = Network.Network()
        net.addStation(st1, st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs, verbose=True)
        adj.setConfig("fix", "ST1 ST2")
        adj.setConfig("use_plugin", "setup_height_plugin")
        adj.setConfig("calculate_setup_heights", "true")
        adj.setConfig("inst_trgt_setup_attributes", "isetup tsetup")
        self.runAdjustment("Test 254", adj)
        # Expected standard error from the numerical derivative of SD wrt
        # a setup height applied at both ends
        eps = 0.01
        dsd = (
            st1.distanceTo(st2, instofst=hgt + eps, trgtofst=hgt + eps)
            - st1.distanceTo(st2, instofst=hgt - eps, trgtofst=hgt - eps)
        ) / (2 * eps)
        expected = error / abs(dsd)
        stderr = np.sqrt(adj.covariance()[0, 0])
        if abs(stderr - expected) > 1.0e-3 * expected:
            self.reportFail(
                "Test 254 setup height error {0} should be {1}".format(
                    stderr, expected
                )
            )

    def test_255_setup_height_default_attributes(self):
        """
        Setup heights use the inst_setup and trgt_setup attributes by default
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.002, -45.001, 15.0))
        obs = [GB(st1, st2), GB(st1, st2, trgthgt=0.5)]
        obs[1].obsvalues[0].trgthgt = 0.0
        obs[1].obsvalues[0].attributes = {"trgt_setup": "B"}
        net = Network.Network()
        net.addStation(st1, st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs)
        adj.setOutputFile(io.StringIO())
        adj.setConfig("fix", "ST1")
        adj.setConfig("use_plugin", "setup_height_plugin")
        adj.setConfig("calculate_setup_heights", "true")
        adj.run()
        self.assertEqual(adj.nparam, 4)

    def test_256_setup_height_gx(self):
        """
        Setup height on an observation with no target station (GX)
        """
        st1 = Station.Station("ST1", llh=(171.0, -45.0, 10.0))
        st2 = Station.Station("ST2", llh=(171.002, -45.001, 15.0))
        obs = [GX(st1, insthgt=0.5), GB(st1, st2, insthgt=0.5)]
        for o in obs:
            o.obsvalues[0].insthgt = 0.0
            o.obsvalues[0].attributes = {"inst_setup": "A"}
        net = Network.Network()
        net.addStation(st1, st2)
        adj = Adjustment.Adjustment(stations=net, observations=obs)
        adj.setOutputFile(io.StringIO())
        adj.setConfig("use_plugin", "setup_height_plugin")
        adj.setConfig("calculate_setup_heights", "true")
        adj.setConfig("fix_setup_height", "A 0.5")
        adj.run()
        self.assertEqual(adj.nparam, 6)
        for code in ("ST1", "ST2"):
            calc = adj.stations.get(code)
            orig = st1 if code == "ST1" else st2
            self.assertLess(calc.distanceTo(orig), 1.0e-6)


if __name__ == "__main__":
    fileunittest.main()
