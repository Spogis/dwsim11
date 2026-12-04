//    How much a reactor's starting point matters: Equilibrium and Gibbs reactors solved cold and from their last solution.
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
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Threading.Tasks;
using System.Xml.Linq;
using DWSIM.GlobalSettings;
using DWSIM.Interfaces;
using DWSIM.UnitOperations.Reactors;
using NUnit.Framework;

namespace DWSIM.Engine.SmokeTests
{
    /// <summary>
    /// A benchmark, ignored unless REACTOR_BENCH_CASE names a flowsheet: every Equilibrium and Gibbs reactor in it is
    /// solved alone while its inlet's temperature (+-30 K), pressure (+-20 %) and flow (+-30 %) are swept up and back
    /// in 25 points, and the flow in a random order, cold (no previous solution) and warm (from its last solution:
    /// UsePreviousSolution / InitializeFromPreviousSolution). One CSV row per solve (REACTOR_BENCH_OUT): solved, time,
    /// and the largest outlet mole fraction difference from the cold solve at the same point.
    /// </summary>
    [TestFixture, Category("Benchmark")]
    public class ReactorStartBenchmark
    {
        [OneTimeSetUp]
        public void RegisterPropertyPackages()
        {
            Settings.AutomationMode = true;
            Settings.InspectorEnabled = false;
            Settings.CultureInfo = "en";
            FlowsheetBase.FlowsheetBase.AddPropPacks();
        }

        static double[] UpAndBack(double lo, double hi, int n)
        {
            int half = (n + 1) / 2;
            var up = Enumerable.Range(0, half).Select(i => lo + (hi - lo) * i / (half - 1)).ToList();
            return up.Concat(up.Take(half - 1).Reverse()).Take(n).ToArray();
        }

        static DWSIM.DynamicRunner.Flowsheet Load(string path)
        {
            var fs = new DWSIM.DynamicRunner.Flowsheet(null, null);
            fs.Init();
            if (path.EndsWith("z", StringComparison.OrdinalIgnoreCase)) fs.LoadZippedXML(path); else fs.LoadFromXML(XDocument.Load(path));
            Settings.SolverTimeoutSeconds = 300;
            fs.SolveFlowsheet2();
            return fs;
        }

        static void SetTolerance(ISimulationObject r, double tol)
        {
            if (r is Reactor_Equilibrium eq) { eq.InternalLoopTolerance = tol; eq.ExternalLoopTolerance = tol; }
        }

        static void SetWarm(ISimulationObject r, bool warm)
        {
            if (r is Reactor_Equilibrium eq) { eq.UsePreviousSolution = warm; eq.PreviousReactionExtents.Clear(); }
            if (r is Reactor_Gibbs g) { g.InitializeFromPreviousSolution = warm; g.InitialEstimates.Clear(); }
        }

        [Test]
        public void SweepTheReactors()
        {
            var path = Environment.GetEnvironmentVariable("REACTOR_BENCH_CASE");
            if (string.IsNullOrEmpty(path)) Assert.Ignore("REACTOR_BENCH_CASE names the flowsheet to benchmark");
            var outFile = Environment.GetEnvironmentVariable("REACTOR_BENCH_OUT") ?? "reactor-starts.csv";
            int perSolve = int.Parse(Environment.GetEnvironmentVariable("REACTOR_BENCH_TIMEOUT") ?? "60", CultureInfo.InvariantCulture);
            var ci = CultureInfo.InvariantCulture;
            bool header = !File.Exists(outFile);
            using var csv = new StreamWriter(outFile, append: true);
            if (header) csv.WriteLine("case,reactor,type,mode,sweep,config,point,factor,solved,seconds,maxdx_vs_cold,error");

            var probe = Load(path);
            var tags = probe.SimulationObjects.Values.Where(o => o is Reactor_Equilibrium || o is Reactor_Gibbs).Select(o => o.GraphicObject.Tag).ToList();
            foreach (var tag in tags)
            {
                foreach (var sweep in new[] { "temperature", "pressure", "flow", "random" })
                {
                    double[] factors = sweep switch
                    {
                        "temperature" => UpAndBack(-30.0, 30.0, 25),
                        "pressure" => UpAndBack(0.8, 1.2, 25),
                        "flow" => UpAndBack(0.7, 1.3, 25),
                        _ => UpAndBack(0.7, 1.3, 13).OrderBy(x => x.GetHashCode() ^ 0x5bd1e995).ToArray()
                    };
                    var reference = new Dictionary<int, double[]>();
                    // REACTOR_BENCH_TIGHT=1 adds a reference solved cold at 1e-7 (Equilibrium reactors), which both settings
                    // are then compared with: whether a gap between cold and warm is the solver's own tolerance.
                    bool tight = Environment.GetEnvironmentVariable("REACTOR_BENCH_TIGHT") == "1";
                    foreach (var config in tight ? new[] { "tight", "cold", "warm" } : new[] { "cold", "warm" })
                    {
                        var fs = Load(path);
                        var r = fs.SimulationObjects.Values.First(o => o.GraphicObject.Tag == tag);
                        var inlet = (DWSIM.Thermodynamics.Streams.MaterialStream)fs.SimulationObjects[r.GraphicObject.InputConnectors[0].AttachedConnector.AttachedFrom.Name];
                        var outlet = (DWSIM.Thermodynamics.Streams.MaterialStream)fs.SimulationObjects[r.GraphicObject.OutputConnectors[0].AttachedConnector.AttachedTo.Name];
                        double T0 = inlet.GetTemperature(), P0 = inlet.GetPressure(), W0 = inlet.GetMassFlow();
                        string mode = r.GetType().GetProperty("ReactorOperationMode")?.GetValue(r)?.ToString() ?? "";
                        SetWarm(r, config == "warm");
                        if (config == "tight") SetTolerance(r, 1e-7);

                        for (int p = 0; p < factors.Length; p++)
                        {
                            var f = factors[p];
                            inlet.SetTemperature(sweep == "temperature" ? T0 + f : T0);
                            inlet.SetPressure(sweep == "pressure" ? P0 * f : P0);
                            inlet.SetMassFlow(sweep == "flow" || sweep == "random" ? W0 * f : W0);
                            ((ISimulationObject)inlet).Solve();
                            if (config != "warm") SetWarm(r, false);

                            var sw = Stopwatch.StartNew();
                            var task = Task.Run(() => r.Solve());
                            bool finished;
                            try { finished = task.Wait(TimeSpan.FromSeconds(perSolve)); } catch (AggregateException) { finished = true; }
                            sw.Stop();
                            if (!finished)
                            {
                                csv.WriteLine(string.Join(",", Path.GetFileName(path), tag, r.GetType().Name, mode, sweep, config, p, f.ToString(ci), 0, sw.Elapsed.TotalSeconds.ToString("0.000", ci), "", "\"TIMEOUT\""));
                                csv.Flush();
                                Environment.Exit(3);
                            }
                            bool ok = !task.IsFaulted;
                            string err = ok ? "" : task.Exception.GetBaseException().Message.Split('\n')[0].Replace("\"", "'");
                            var x = ok ? (double[])outlet.GetOverallComposition().Clone() : null;
                            string dx = "";
                            string refConfig = tight ? "tight" : "cold";
                            if (ok && config == refConfig) reference[p] = x;
                            if (ok && config != refConfig && reference.TryGetValue(p, out var x0) && x0.Length == x.Length)
                                dx = Enumerable.Range(0, x.Length).Max(i => Math.Abs(x[i] - x0[i])).ToString("E2", ci);
                            csv.WriteLine(string.Join(",", Path.GetFileName(path), tag, r.GetType().Name, mode, sweep, config, p, f.ToString(ci),
                                ok ? 1 : 0, sw.Elapsed.TotalSeconds.ToString("0.0000", ci), dx, "\"" + err + "\""));
                            csv.Flush();
                        }
                    }
                }
                TestContext.Progress.WriteLine($"  {Path.GetFileName(path)} {tag} done");
            }
        }
    }
}
