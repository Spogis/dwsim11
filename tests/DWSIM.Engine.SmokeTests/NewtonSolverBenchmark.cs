//    A flowsheet solved as saved and then with its largest feed moved, counted in NewtonSolver evaluations: the measure
//    of the NewtonSolver experiments (DWSIM_EXP_NEWTONEPS, _NEWTONCACHE, _SHAMANSKII, _DOGLEG), one process per setting.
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
using System.Xml.Linq;
using DWSIM.GlobalSettings;
using DWSIM.MathOps.MathEx.Optimization;
using DWSIM.Thermodynamics.PropertyPackages;
using DWSIM.Thermodynamics.Streams;
using NUnit.Framework;

namespace DWSIM.Engine.SmokeTests
{
    /// <summary>
    /// Ignored unless NEWTON_BENCH_CASE names a flowsheet. Solves it as saved, then with the largest feed at 0.9, 0.95,
    /// 1.05, 1.1 times its flow (each from the previous solution, as a study does), and writes one CSV row per solve to
    /// NEWTON_BENCH_OUT: errors, seconds, NewtonSolver evaluations of F, K-value evaluations, and every material stream's
    /// temperature and mass flow (to compare answers between settings).
    /// </summary>
    [TestFixture, Category("Benchmark")]
    public class NewtonSolverBenchmark
    {
        [Test]
        public void SolveTheStudy()
        {
            var path = Environment.GetEnvironmentVariable("NEWTON_BENCH_CASE");
            if (string.IsNullOrEmpty(path)) Assert.Ignore("NEWTON_BENCH_CASE names the flowsheet");
            var outFile = Environment.GetEnvironmentVariable("NEWTON_BENCH_OUT") ?? "newton.csv";
            var config = Environment.GetEnvironmentVariable("NEWTON_BENCH_CONFIG") ?? "base";
            var ci = CultureInfo.InvariantCulture;
            Settings.AutomationMode = true; Settings.InspectorEnabled = false; Settings.CultureInfo = "en";
            Settings.SolverTimeoutSeconds = int.Parse(Environment.GetEnvironmentVariable("NEWTON_BENCH_TIMEOUT") ?? "300", ci);
            FlowsheetBase.FlowsheetBase.AddPropPacks();

            var fs = new DWSIM.DynamicRunner.Flowsheet(null, null);
            fs.Init();
            if (path.EndsWith("z", StringComparison.OrdinalIgnoreCase)) fs.LoadZippedXML(path); else fs.LoadFromXML(XDocument.Load(path));

            // NEWTON_BENCH_TIGHT=1: every Equilibrium reactor solved to 1e-7 (its default 1e-3 / 1e-2 leaves the outlet
            // that far from equilibrium, and two solution paths stop at different places inside it)
            if (Environment.GetEnvironmentVariable("NEWTON_BENCH_TIGHT") == "1")
                foreach (var r in fs.SimulationObjects.Values.OfType<DWSIM.UnitOperations.Reactors.Reactor_Equilibrium>())
                { r.InternalLoopTolerance = 1e-7; r.ExternalLoopTolerance = 1e-7; }
            var streams = fs.SimulationObjects.Values.OfType<MaterialStream>().OrderBy(s => s.GraphicObject.Tag).ToList();
            var feed = streams.Where(s => s.GraphicObject.InputConnectors[0].IsAttached == false && s.GraphicObject.OutputConnectors[0].IsAttached)
                              .OrderByDescending(s => s.GetMassFlow()).FirstOrDefault();
            double W0 = feed?.GetMassFlow() ?? 0.0;

            bool header = !File.Exists(outFile);
            using var csv = new StreamWriter(outFile, append: true);
            if (header) csv.WriteLine("config,case,point,factor,errors,seconds,newton_f,kvalues,sadj_solves,first_error,state");

            var factors = new[] { 1.0, 0.9, 0.95, 1.05, 1.1 };
            for (int p = 0; p < factors.Length; p++)
            {
                if (feed != null && p > 0) { feed.SetMassFlow(W0 * factors[p]); }
                long f0 = NewtonSolver.FunctionEvaluations, k0 = PropertyPackage.KValueEvaluations, a0 = DWSIM.FlowsheetSolver.SimultaneousAdjustExperiment.FlowsheetSolves;
                var sw = Stopwatch.StartNew();
                var errs = fs.SolveFlowsheet2();
                sw.Stop();
                var state = string.Join(";", streams.Select(s => s.GetTemperature().ToString("G10", ci) + ":" + s.GetMassFlow().ToString("G10", ci)));
                csv.WriteLine(string.Join(",", config, Path.GetFileName(path), p, factors[p].ToString(ci), errs?.Count ?? 0,
                    sw.Elapsed.TotalSeconds.ToString("0.000", ci), NewtonSolver.FunctionEvaluations - f0, PropertyPackage.KValueEvaluations - k0, DWSIM.FlowsheetSolver.SimultaneousAdjustExperiment.FlowsheetSolves - a0,
                    "\"" + (errs != null && errs.Count > 0 ? errs[0].Message.Split('\n')[0].Replace("\"", "'").Replace(",", ";") : "") + "\"", state));
                csv.Flush();
                if (feed == null) break;
            }
        }
    }
}
