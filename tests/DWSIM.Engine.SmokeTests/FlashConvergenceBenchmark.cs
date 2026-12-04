//    The nested-loops flash on a grid of mixtures and conditions, counted in K-value evaluations: the measure of the
//    convergence experiments (ConvergenceExperiments), each switched on in its own process.
//
//    This file is part of DWSIM.
//
//    DWSIM is free software: you can redistribute it and/or modify
//    it under the terms of the GNU General Public License as published by
//    the Free Software Foundation, either version 3 of the License, or
//    (at your option) any later version.
//
//    DWSIM is distributed in the hope that it will be useful,
//    but WITHOUT ANY WARRANTY; without even the implied warranty of
//    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//    GNU General Public License for more details.
//
//    You should have received a copy of the GNU General Public License
//    along with DWSIM.  If not, see <http://www.gnu.org/licenses/>.

using System;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Threading.Tasks;
using DWSIM.GlobalSettings;
using DWSIM.Thermodynamics.PropertyPackages;
using State = DWSIM.Thermodynamics.PropertyPackages.State;
using DWSIM.Thermodynamics.PropertyPackages.Auxiliary.FlashAlgorithms;
using DWSIM.Thermodynamics.Streams;
using NUnit.Framework;

namespace DWSIM.Engine.SmokeTests
{
    /// <summary>
    /// Ignored unless FLASH_BENCH_OUT names the CSV to append to. Every mixture is flashed PT on a grid of temperature
    /// and pressure, TV (bubble and dew pressure) on a grid of temperature and PV (bubble and dew temperature) on a grid
    /// of pressure, each flash alone with a time limit (FLASH_BENCH_TIMEOUT, s). One row per flash: the K-value
    /// evaluations it took, its time, and its answer (vapour fraction, pressure or temperature, first mole fraction).
    /// </summary>
    [TestFixture, Category("Benchmark")]
    public class FlashConvergenceBenchmark
    {
        static (string name, string pp, string[] comps, double[] z, double[] T, double[] P)[] Systems = new[]
        {
            ("natural gas", "PR", new[] { "Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane", "N-butane", "N-pentane", "N-hexane" },
                new[] { 0.02, 0.03, 0.80, 0.07, 0.04, 0.02, 0.01, 0.01 }, Grid(180, 300, 13), Grid(5e5, 90e5, 13)),
            ("methane/n-butane", "PR", new[] { "Methane", "N-butane" }, new[] { 0.7, 0.3 }, Grid(240, 354, 13), Grid(5e5, 110e5, 13)),
            ("CO2/methane/nitrogen", "PR", new[] { "Carbon dioxide", "Methane", "Nitrogen" }, new[] { 0.90, 0.07, 0.03 }, Grid(230, 300, 13), Grid(20e5, 90e5, 13)),
            ("C3/nC4/nC5", "SRK", new[] { "Propane", "N-butane", "N-pentane" }, new[] { 0.3, 0.4, 0.3 }, Grid(270, 420, 13), Grid(1e5, 35e5, 13)),
            ("ethanol/water", "NRTL", new[] { "Ethanol", "Water" }, new[] { 0.3, 0.7 }, Grid(340, 380, 13), Grid(0.5e5, 3e5, 13)),
            ("benzene/toluene/xylene", "PR", new[] { "Benzene", "Toluene", "O-xylene" }, new[] { 0.4, 0.4, 0.2 }, Grid(340, 450, 13), Grid(0.5e5, 3e5, 13)),
        };

        static double[] Grid(double a, double b, int n) => Enumerable.Range(0, n).Select(i => a + (b - a) * i / (n - 1)).ToArray();

        [Test]
        public void FlashTheGrid()
        {
            var outFile = Environment.GetEnvironmentVariable("FLASH_BENCH_OUT");
            if (string.IsNullOrEmpty(outFile)) Assert.Ignore("FLASH_BENCH_OUT names the CSV to write");
            int timeout = int.Parse(Environment.GetEnvironmentVariable("FLASH_BENCH_TIMEOUT") ?? "20", CultureInfo.InvariantCulture);
            var only = Environment.GetEnvironmentVariable("FLASH_BENCH_KINDS") ?? "PT,TV,PV";
            var config = Environment.GetEnvironmentVariable("FLASH_BENCH_CONFIG") ?? "base";
            var ci = CultureInfo.InvariantCulture;
            Settings.AutomationMode = true; Settings.InspectorEnabled = false; Settings.CultureInfo = "en";
            FlowsheetBase.FlowsheetBase.AddPropPacks();
            bool header = !File.Exists(outFile);
            using var csv = new StreamWriter(outFile, append: true);
            if (header) csv.WriteLine("config,system,kind,spec1,spec2,solved,kvalues,seconds,result,x0,error");

            foreach (var sys in Systems)
            {
                var fs = new DWSIM.DynamicRunner.Flowsheet(null, null); fs.Init();
                foreach (var c in sys.comps) fs.AddCompound(c);
                PropertyPackage pp = sys.pp switch
                {
                    "SRK" => new SRKPropertyPackage(),
                    "NRTL" => new NRTLPropertyPackage(),
                    _ => new PengRobinsonPropertyPackage()
                };
                pp.Flowsheet = fs; fs.AddPropertyPackage(pp);
                var obj = fs.AddObject(DWSIM.Interfaces.Enums.GraphicObjects.ObjectType.MaterialStream, 0, 0, Guid.NewGuid().ToString());
                var ms = (MaterialStream)fs.SimulationObjects[obj.Name];
                ms.SetFlowsheet(fs); ms.SetPropertyPackage(pp); ms.SetOverallComposition(sys.z);
                ms.SetTemperature(300); ms.SetPressure(1e5); ms.SetMassFlow(1.0);
                pp.CurrentMaterialStream = ms;
                var flash = new NestedLoops();

                void Row(string kind, double s1, double s2, Func<object[]> run, int resultIndex)
                {
                    long k0 = PropertyPackage.KValueEvaluations;
                    var sw = Stopwatch.StartNew();
                    object[] res = null; string err = "";
                    var task = Task.Run(() => run());
                    bool finished;
                    try { finished = task.Wait(TimeSpan.FromSeconds(timeout)); } catch (AggregateException) { finished = true; }
                    sw.Stop();
                    if (!finished) err = "TIMEOUT";
                    else if (task.IsFaulted) err = task.Exception.GetBaseException().Message.Split('\n')[0].Replace("\"", "'").Replace(",", ";");
                    else res = task.Result;
                    long kv = PropertyPackage.KValueEvaluations - k0;
                    double r = res != null ? Convert.ToDouble(res[resultIndex]) : double.NaN;
                    double x0 = res != null ? ((double[])res[2])[0] : double.NaN;
                    bool ok = res != null && double.IsFinite(r);
                    csv.WriteLine(string.Join(",", config, sys.name, kind, s1.ToString("R", ci), s2.ToString("R", ci), ok ? 1 : 0, kv,
                        sw.Elapsed.TotalSeconds.ToString("0.00000", ci), r.ToString("R", ci), x0.ToString("R", ci), err));
                    csv.Flush();
                    if (!finished) { Environment.Exit(3); }
                }

                if (only.Contains("HS"))
                    foreach (var T in sys.T) foreach (var P in sys.P)
                        Row("HS", T, P, () =>
                        {
                            // the departure functions of the cubic packages, liquid and vapour, 20 times each
                            double h = 0, s = 0;
                            for (int rep = 0; rep < 20; rep++)
                            {
                                h = pp.DW_CalcEnthalpy(sys.z, T, P, State.Liquid) + pp.DW_CalcEnthalpy(sys.z, T, P, State.Vapor);
                                s = pp.DW_CalcEntropy(sys.z, T, P, State.Liquid) + pp.DW_CalcEntropy(sys.z, T, P, State.Vapor);
                            }
                            return new object[] { h, s, sys.z };
                        }, 1);
                if (only.Contains("PT"))
                    foreach (var T in sys.T) foreach (var P in sys.P)
                        Row("PT", T, P, () => (object[])flash.Flash_PT(sys.z, P, T, pp), 1);
                if (only.Contains("TV"))
                    foreach (var T in sys.T) foreach (var V in new[] { 0.0, 1.0 })
                        Row("TV", T, V, () => (object[])flash.Flash_TV(sys.z, T, V, 0.0, pp), 4);
                if (only.Contains("PV"))
                    foreach (var P in sys.P) foreach (var V in new[] { 0.0, 1.0 })
                        Row("PV", P, V, () => (object[])flash.Flash_PV(sys.z, P, V, 0.0, pp), 4);
                TestContext.Progress.WriteLine($"  {sys.name} done");
            }
        }
    }
}
