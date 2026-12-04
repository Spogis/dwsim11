'    The simultaneous adjust solver, experimental variant (DWSIM_EXP_SADJ=1): full Newton steps from the first iteration
'    under a backtracking line search, the Jacobian by central differences once and then updated by Broyden's rule,
'    and a step cap that holds for negative manipulated variables too.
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

Public NotInheritable Class SimultaneousAdjustExperiment

    Public Shared ReadOnly Enabled As Boolean = Environment.GetEnvironmentVariable("DWSIM_EXP_SADJ") = "1"

    ''' <summary>Experiment counter: flowsheet solves made by the simultaneous adjust solver (either variant).</summary>
    Public Shared FlowsheetSolves As Long = 0

    ''' <summary>
    ''' Solves F(x) = 0 for the manipulated variables x, F being the adjusts' errors after a flowsheet solve at x. Returns
    ''' when every |F_i| is below its tolerance; throws when the iterations run out or no step lowers the errors.
    ''' </summary>
    Public Shared Function Solve(x0 As Double(), tols As Double(), F As Func(Of Double(), Double()),
                                 report As Action(Of Integer, Double), maxIterations As Integer) As Double()

        Dim n = x0.Length
        Dim x = CType(x0.Clone(), Double())
        Dim fx = F(x)
        Dim err = SumSq(fx)
        If Converged(fx, tols) Then Return x

        Dim J = Gradient(F, x)
        Dim fresh As Boolean = True

        For it = 1 To maxIterations

            report(it, err)

            Dim dx = SolveLinear(J, fx.Select(Function(v) -v).ToArray())
            If dx Is Nothing OrElse dx.Any(Function(v) Double.IsNaN(v) OrElse Double.IsInfinity(v)) Then
                If fresh Then Throw New Exception("The simultaneous adjust solver found a singular Jacobian: the manipulated variables don't change the controlled ones.")
                J = Gradient(F, x) : fresh = True
                Continue For
            End If

            ' no manipulated variable moves by more than its own size (or 1 where it is near zero) in one step,
            ' the whole step shortened along its direction
            Dim worst As Double = 0.0
            For i = 0 To n - 1
                worst = Math.Max(worst, Math.Abs(dx(i)) / Math.Max(Math.Abs(x(i)), 1.0))
            Next
            If worst > 1.0 Then
                For i = 0 To n - 1
                    dx(i) /= worst
                Next
            End If

            ' full step first, halved while the errors do not fall (four times at most)
            Dim t As Double = 1.0
            Dim xt(n - 1), ft() As Double
            Dim accepted As Boolean = False
            For ls = 0 To 4
                For i = 0 To n - 1
                    xt(i) = x(i) + t * dx(i)
                Next
                ft = F(xt)
                If SumSq(ft) < err Then
                    accepted = True
                    Exit For
                End If
                t *= 0.5
            Next

            If Not accepted Then
                If fresh Then Throw New Exception(String.Format("The simultaneous adjust solver stopped without meeting the targets (sum of squared errors {0:G4}): no step along the Newton direction lowers the errors.", err))
                ' a Broyden Jacobian that no longer points downhill: the real one at x (the flowsheet is left at the
                ' last trial point, so F is evaluated at x again with it)
                fx = F(x)
                J = Gradient(F, x) : fresh = True
                Continue For
            End If

            ' Broyden's update with the step taken: J += (y - J s) s' / (s' s)
            Dim s(n - 1), y(n - 1) As Double
            Dim ss As Double = 0.0
            For i = 0 To n - 1
                s(i) = xt(i) - x(i)
                y(i) = ft(i) - fx(i)
                ss += s(i) * s(i)
            Next
            If ss > 0.0 Then
                For r = 0 To n - 1
                    Dim Js As Double = 0.0
                    For c = 0 To n - 1
                        Js += J(r, c) * s(c)
                    Next
                    Dim d = (y(r) - Js) / ss
                    For c = 0 To n - 1
                        J(r, c) += d * s(c)
                    Next
                Next
            End If
            fresh = False

            x = CType(xt.Clone(), Double())
            fx = ft
            err = SumSq(fx)
            If Converged(fx, tols) Then Return x

        Next

        Throw New Exception(String.Format("The simultaneous adjust solver reached {0} iterations (sum of squared errors {1:G4}).", maxIterations, err))

    End Function

    Private Shared Function Converged(fx As Double(), tols As Double()) As Boolean
        For i = 0 To fx.Length - 1
            If Not Math.Abs(fx(i)) < tols(i) Then Return False
        Next
        Return True
    End Function

    Private Shared Function SumSq(v As Double()) As Double
        Dim s As Double = 0.0
        For Each e In v
            s += e * e
        Next
        Return s
    End Function

    ''' <summary>Central differences of 1 % (relative; absolute 0.01 at zero), as the original solver takes them.</summary>
    Private Shared Function Gradient(F As Func(Of Double(), Double()), x As Double()) As Double(,)
        Dim n = x.Length
        Dim g(n - 1, n - 1) As Double
        For i = 0 To n - 1
            Dim x2 = CType(x.Clone(), Double()), x3 = CType(x.Clone(), Double())
            Dim h = If(x(i) <> 0.0, 0.01 * Math.Abs(x(i)), 0.01)
            x2(i) += h : x3(i) -= h
            Dim f2 = F(x2), f3 = F(x3)
            For k = 0 To n - 1
                g(k, i) = (f2(k) - f3(k)) / (2.0 * h)
            Next
        Next
        Return g
    End Function

    Private Shared Function SolveLinear(A As Double(,), b As Double()) As Double()
        Dim n = b.Length
        Dim M(n - 1, n) As Double
        For r = 0 To n - 1
            For c = 0 To n - 1
                M(r, c) = A(r, c)
            Next
            M(r, n) = b(r)
        Next
        For c = 0 To n - 1
            Dim piv = c
            For r = c + 1 To n - 1
                If Math.Abs(M(r, c)) > Math.Abs(M(piv, c)) Then piv = r
            Next
            If M(piv, c) = 0.0 Then Return Nothing
            If piv <> c Then
                For q = 0 To n
                    Dim tmp = M(c, q) : M(c, q) = M(piv, q) : M(piv, q) = tmp
                Next
            End If
            For r = c + 1 To n - 1
                Dim fct = M(r, c) / M(c, c)
                For q = c To n
                    M(r, q) -= fct * M(c, q)
                Next
            Next
        Next
        Dim xs(n - 1) As Double
        For r = n - 1 To 0 Step -1
            Dim sm = M(r, n)
            For q = r + 1 To n - 1
                sm -= M(r, q) * xs(q)
            Next
            xs(r) = sm / M(r, r)
        Next
        Return xs
    End Function

End Class
