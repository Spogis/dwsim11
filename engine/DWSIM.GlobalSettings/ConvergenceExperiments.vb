'    Switches for the convergence experiments: each new method stays off unless its environment variable is "1", so
'    one build measures the old and the new behaviour side by side, one process per setting.
'
'    This file is part of DWSIM.
'
'    DWSIM is free software: you can redistribute it and/or modify
'    it under the terms of the GNU General Public License as published by
'    the Free Software Foundation, either version 3 of the License, or
'    (at your option) any later version.
'
'    DWSIM is distributed in the hope that it will be useful,
'    but WITHOUT ANY WARRANTY; without even the implied warranty of
'    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
'    GNU General Public License for more details.
'
'    You should have received a copy of the GNU General Public License
'    along with DWSIM.  If not, see <http://www.gnu.org/licenses/>.

Public NotInheritable Class ConvergenceExperiments

    Private Shared Function Flag(name As String) As Boolean
        Return Environment.GetEnvironmentVariable(name) = "1"
    End Function

    ''' <summary>DWSIM_EXP_CUBIC: the cubic EOS roots of Poly_Roots from the closed-form solver instead of three Newton starts.</summary>
    Public Shared ReadOnly CubicClosedForm As Boolean = Flag("DWSIM_EXP_CUBIC")

    ''' <summary>DWSIM_EXP_TVLN: the TV flash's outer Newton on ln(sum) in ln P, the PV flash's on ln(sum) in 1/T.</summary>
    Public Shared ReadOnly SaturationLogNewton As Boolean = Flag("DWSIM_EXP_TVLN")

    ''' <summary>DWSIM_EXP_FLASHACC: Anderson acceleration of the successive substitution on ln K in the nested-loops flashes.</summary>
    Public Shared ReadOnly FlashAnderson As Boolean = Flag("DWSIM_EXP_FLASHACC")

    ''' <summary>DWSIM_EXP_NEWTONEPS: NewtonSolver tries its finite-difference perturbations from 1e-6 (relative) instead of 1e-12.</summary>
    Public Shared ReadOnly NewtonPerturbationFirst As Boolean = Flag("DWSIM_EXP_NEWTONEPS")

    ''' <summary>DWSIM_EXP_SHAMANSKII: NewtonSolver takes a second step on the same Jacobian (Shamanskii) when it reduces the residual.</summary>
    Public Shared ReadOnly NewtonShamanskii As Boolean = Flag("DWSIM_EXP_SHAMANSKII")

    ''' <summary>DWSIM_EXP_DOGLEG: NewtonSolver runs once with a trust region (Powell's dogleg) instead of its ladder of restarts.</summary>
    Public Shared ReadOnly NewtonDogleg As Boolean = Flag("DWSIM_EXP_DOGLEG")

    ''' <summary>Experiment counter: evaluations of F made by NewtonSolver, Jacobians included.</summary>
    Public Shared NewtonFunctionEvaluations As Long = 0

End Class
