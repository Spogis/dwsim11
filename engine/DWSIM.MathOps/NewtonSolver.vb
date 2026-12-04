'    Copyright 2020 Daniel Wagner O. de Medeiros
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

Namespace MathEx.Optimization

    Public Class NewtonSolver

        ' --- convergence experiments (environment switches, off by default) ---
        ''' <summary>Experiment counter: evaluations of F by every NewtonSolver, Jacobians included, since the process started.</summary>
        Public Shared FunctionEvaluations As Long = 0
        Private Shared ReadOnly ExpEps As Boolean = Environment.GetEnvironmentVariable("DWSIM_EXP_NEWTONEPS") = "1"
        Private Shared ReadOnly ExpCache As Boolean = Environment.GetEnvironmentVariable("DWSIM_EXP_NEWTONCACHE") = "1"
        Private Shared ReadOnly ExpShamanskii As Boolean = Environment.GetEnvironmentVariable("DWSIM_EXP_SHAMANSKII") = "1"
        Private Shared ReadOnly ExpDogleg As Boolean = Environment.GetEnvironmentVariable("DWSIM_EXP_DOGLEG") = "1"
        ''' <summary>DWSIM_EXP_SHAM_M: how many steps Shamanskii may take on one Jacobian after the Newton step (1 by default).</summary>
        Private Shared ReadOnly ExpShamM As Integer = ShamSteps()
        ''' <summary>DWSIM_EXP_SHAM_LOCAL: the Shamanskii step only after a full Newton step.</summary>
        Private Shared ReadOnly ShamLocal As Boolean = Environment.GetEnvironmentVariable("DWSIM_EXP_SHAM_LOCAL") = "1"
        Private Shared Function ShamSteps() As Integer
            Dim m As Integer
            If Integer.TryParse(Environment.GetEnvironmentVariable("DWSIM_EXP_SHAM_M"), m) AndAlso m > 1 Then Return m
            Return 1
        End Function
        Private _cacheX As Double() = Nothing
        Private _shamRejected As Integer = 0
        Private Shared ReadOnly TraceFile As String = Environment.GetEnvironmentVariable("DWSIM_NEWTON_TRACE_FILE")
        Private Shared ReadOnly TraceLock As New Object()
        Private Shared Sub Trace(line As String)
            If String.IsNullOrEmpty(TraceFile) Then Exit Sub
            SyncLock TraceLock
                IO.File.AppendAllText(TraceFile, line & Environment.NewLine)
            End SyncLock
        End Sub
        Private _shamPause As Integer = 0
        Private _cacheF As Double() = Nothing

        ''' <summary>
        ''' F counted, and with DWSIM_EXP_NEWTONCACHE the value at the point of the last call handed back without calling F
        ''' again: the line search evaluates the point it accepts, and the next iteration used to evaluate it once more.
        ''' Only the last call is kept, so a hit means that F's own state is already the one of this point.
        ''' </summary>
        Private Function Counted(f As Func(Of Double(), Double())) As Func(Of Double(), Double())
            _cacheX = Nothing
            _cacheF = Nothing
            Return Function(xx As Double()) As Double()
                       If ExpCache AndAlso _cacheX IsNot Nothing AndAlso _cacheF IsNot Nothing AndAlso xx.Length = _cacheX.Length Then
                           Dim same As Boolean = True
                           For i = 0 To xx.Length - 1
                               If xx(i) <> _cacheX(i) Then
                                   same = False
                                   Exit For
                               End If
                           Next
                           If same Then Return _cacheF.Clone()
                       End If
                       Threading.Interlocked.Increment(FunctionEvaluations)
                       Dim r = f(xx)
                       If ExpCache AndAlso r IsNot Nothing Then
                           _cacheX = xx.Clone()
                           _cacheF = r.Clone()
                       End If
                       Return r
                   End Function
        End Function

        ''' <summary>The step cap of solve_internal, applied to dx in place.</summary>
        Private Sub CapStep(x As Double(), dx As Double())
            If ScaleWholeStep Then
                Dim xmax As Double = 0.0
                For i = 0 To x.Length - 1
                    If Math.Abs(x(i)) > xmax Then xmax = Math.Abs(x(i))
                Next
                Dim floor As Double = 0.001 * xmax
                Dim worst As Double = 0.0
                For i = 0 To x.Length - 1
                    Dim r As Double = Math.Abs(dx(i)) / Math.Max(Math.Abs(x(i)), floor)
                    If r > worst Then worst = r
                Next
                If worst > MaximumDelta Then
                    Dim sc As Double = MaximumDelta / worst
                    For i = 0 To x.Length - 1
                        dx(i) *= sc
                    Next
                End If
            Else
                For i = 0 To x.Length - 1
                    If Math.Abs(x(i)) >= 1.0E-20 AndAlso Math.Abs(dx(i) / x(i)) > MaximumDelta Then
                        dx(i) = Math.Sign(dx(i)) * Math.Abs(x(i)) * MaximumDelta
                    End If
                Next
            End If
        End Sub

        ''' <summary>
        ''' Newton with a trust region (Powell's dogleg) on the merit |F|^2/2, in variables scaled by their size: one run,
        ''' the step between the Newton step and the steepest-descent (Cauchy) step chosen by the region, which grows after
        ''' a step that did what its linear model said and shrinks after one that did not - in place of the restarts of
        ''' the damping ladder. Throws ArgumentException when the region collapses or the iterations run out.
        ''' </summary>
        Private Function solve_dogleg(epsilon As Double, functionbody As Func(Of Double(), Double()), vars As Double()) As Double()

            fxb = functionbody
            Dim n = vars.Length
            Dim x = CType(vars.Clone(), Double())
            Dim fx = fxb.Invoke(x)
            Dim fsum = MathEx.Common.SumSqr(fx)
            Dim radius As Double = -1.0
            _Iterations = 0

            Do
                If Double.IsNaN(fsum) Then Throw New ArgumentException("dogleg: NaN")
                If fsum < Tolerance Then Exit Do
                If _Iterations > MaxIterations Then Throw New ArgumentException("dogleg: not converged")

                _jacobian = True
                Dim J = gradient(epsilon, x, fx)
                _jacobian = False

                ' scaled variables u = D x
                Dim xmax As Double = 0.0
                For i = 0 To n - 1
                    xmax = Math.Max(xmax, Math.Abs(x(i)))
                Next
                Dim D(n - 1) As Double
                For i = 0 To n - 1
                    D(i) = 1.0 / Math.Max(Math.Max(Math.Abs(x(i)), 0.001 * xmax), 1.0E-10)
                Next
                Dim Ju(n - 1, n - 1) As Double
                For r = 0 To n - 1
                    For c = 0 To n - 1
                        Ju(r, c) = J(r, c) / D(c)
                    Next
                Next

                ' Newton step in u, through the same row and column equilibration as solve_internal
                Dim rs(n - 1), cs(n - 1) As Double
                For r = 0 To n - 1
                    Dim m As Double = 0.0
                    For c = 0 To n - 1
                        m = Math.Max(m, Math.Abs(Ju(r, c)))
                    Next
                    rs(r) = If(m > 0.0, 1.0 / m, 1.0)
                Next

                ' the merit the region is judged on: each equation divided by the largest entry of its row (the
                ' scaling the line search uses with ScaleLineSearchRows), fixed for this iteration so that the model
                ' and F are measured alike - unscaled, a material balance weighted 1e6 decides every step alone
                Dim fxs(n - 1) As Double
                Dim fsums As Double = 0.0
                For r = 0 To n - 1
                    fxs(r) = rs(r) * fx(r)
                    fsums += fxs(r) * fxs(r)
                Next
                For c = 0 To n - 1
                    Dim m As Double = 0.0
                    For r = 0 To n - 1
                        m = Math.Max(m, Math.Abs(rs(r) * Ju(r, c)))
                    Next
                    cs(c) = If(m > 0.0, 1.0 / m, 1.0)
                Next
                Dim As_(n - 1, n - 1), bs(n - 1) As Double
                For r = 0 To n - 1
                    bs(r) = -rs(r) * fx(r)
                    For c = 0 To n - 1
                        As_(r, c) = rs(r) * Ju(r, c) * cs(c)
                    Next
                Next
                Dim uN(n - 1) As Double
                Dim newtonOK As Boolean = True
                Try
                    Dim z = MathNet.Numerics.LinearAlgebra.Matrix(Of Double).Build.DenseOfArray(As_).Solve(
                        MathNet.Numerics.LinearAlgebra.Vector(Of Double).Build.DenseOfArray(bs)).ToArray()
                    For c = 0 To n - 1
                        uN(c) = cs(c) * z(c)
                        If Double.IsNaN(uN(c)) OrElse Double.IsInfinity(uN(c)) Then newtonOK = False
                    Next
                Catch ex As Exception
                    newtonOK = False
                End Try

                ' Cauchy step: along -g = -(R Ju)' (R F), to the minimum of the linear model
                Dim g(n - 1) As Double
                For c = 0 To n - 1
                    Dim s As Double = 0.0
                    For r = 0 To n - 1
                        s += rs(r) * Ju(r, c) * fxs(r)
                    Next
                    g(c) = s
                Next
                Dim gg As Double = 0.0, Jg2 As Double = 0.0
                For c = 0 To n - 1
                    gg += g(c) * g(c)
                Next
                For r = 0 To n - 1
                    Dim s As Double = 0.0
                    For c = 0 To n - 1
                        s += rs(r) * Ju(r, c) * g(c)
                    Next
                    Jg2 += s * s
                Next
                Dim uC(n - 1) As Double
                Dim tau As Double = If(Jg2 > 0.0, gg / Jg2, 0.0)
                For c = 0 To n - 1
                    uC(c) = -tau * g(c)
                Next

                Dim nN As Double = If(newtonOK, Math.Sqrt(uN.Sum(Function(v) v * v)), Double.PositiveInfinity)
                Dim nC As Double = Math.Sqrt(uC.Sum(Function(v) v * v))
                ' the first region: the Newton step under the solver's own cap on a relative change
                ' the region's radius goes up to MaximumDelta for every variable at once; a step that would move any one
                ' variable by more than MaximumDelta of its size is shortened along its own direction (the cap of the
                ' Newton step in solve_internal, with ScaleWholeStep)
                Dim rmax As Double = MaximumDelta * Math.Sqrt(n)
                If radius < 0.0 Then radius = Math.Min(If(newtonOK, nN, nC), rmax)
                radius = Math.Min(radius, rmax)
                If radius <= 0.0 Then Throw New ArgumentException("dogleg: zero step")

                Dim accepted As Boolean = False
                For trial = 1 To 30
                    Dim u(n - 1) As Double
                    If newtonOK AndAlso nN <= radius Then
                        u = uN
                    ElseIf nC >= radius OrElse Not newtonOK Then
                        For c = 0 To n - 1
                            u(c) = uC(c) * radius / Math.Max(nC, 1.0E-300)
                        Next
                    Else
                        ' the point where the segment from the Cauchy step to the Newton step leaves the region
                        Dim a As Double = 0.0, b As Double = 0.0, cc As Double = nC * nC - radius * radius
                        For c = 0 To n - 1
                            Dim dd = uN(c) - uC(c)
                            a += dd * dd
                            b += 2.0 * uC(c) * dd
                        Next
                        Dim beta = (-b + Math.Sqrt(Math.Max(b * b - 4.0 * a * cc, 0.0))) / (2.0 * a)
                        For c = 0 To n - 1
                            u(c) = uC(c) + beta * (uN(c) - uC(c))
                        Next
                    End If
                    Dim umax As Double = u.Max(Function(v) Math.Abs(v))
                    If umax > MaximumDelta Then
                        Dim shrink = MaximumDelta / umax
                        Dim us(n - 1) As Double
                        For c = 0 To n - 1
                            us(c) = u(c) * shrink
                        Next
                        u = us
                    End If
                    Dim stepNorm As Double = Math.Sqrt(u.Sum(Function(v) v * v))

                    ' the linear model's prediction, and what F does
                    Dim pred As Double = fsums
                    Dim lin As Double = 0.0
                    For r = 0 To n - 1
                        Dim s As Double = fxs(r)
                        For c = 0 To n - 1
                            s += rs(r) * Ju(r, c) * u(c)
                        Next
                        lin += s * s
                    Next
                    pred -= lin
                    Dim xt(n - 1) As Double
                    For c = 0 To n - 1
                        xt(c) = x(c) + u(c) / D(c)
                    Next
                    Dim ft = fxb.Invoke(xt)
                    Dim ftsum = MathEx.Common.SumSqr(ft)
                    Dim ftsums As Double = 0.0
                    For r = 0 To n - 1
                        ftsums += (rs(r) * ft(r)) ^ 2
                    Next
                    Dim rho As Double = If(pred > 0.0 AndAlso Not Double.IsNaN(ftsums), (fsums - ftsums) / pred, -1.0)

                    If rho > 0.0001 Then
                        x = xt
                        fx = ft
                        fsum = ftsum
                        accepted = True
                        If rho > 0.75 AndAlso stepNorm >= 0.99 * radius Then radius = Math.Min(2.0 * radius, rmax)
                        If rho < 0.25 Then radius = 0.5 * stepNorm
                        Exit For
                    Else
                        radius = 0.25 * stepNorm
                        If radius < 1.0E-12 Then Exit For
                    End If
                Next
                If Not accepted Then Throw New ArgumentException("dogleg: region collapsed")
                _Iterations += 1
            Loop

            _jac = Nothing
            Return x

        End Function

        ''' <summary>
        ''' Lets this solve take Shamanskii steps (with DWSIM_EXP_SHAMANSKII=1): further steps on the same Jacobian while they
        ''' lower the residual. Off by default: a caller whose equations have more than one root - the Equilibrium reactor's
        ''' ideal extents - can be carried to another root by the faster steps.
        ''' </summary>
        Public Property UseShamanskii As Boolean = False

        Public Property Tolerance As Double = 0.0001

        Public Property MaxIterations As Integer = 100

        Public Property EnableDamping As Boolean = True

        Public Property UseBroydenApproximation As Boolean = False

        Public Property ExpandFactor As Double = 1.5

        Public Property MaximumDelta As Double = 0.5

        ''' <summary>
        ''' How MaximumDelta is applied. False (the default): each component of the Newton step larger than
        ''' MaximumDelta times its own variable is clipped to that on its own, which changes the direction of
        ''' the step. True: the step is scaled as a whole so that its largest relative change is MaximumDelta,
        ''' the relative change being measured against max(|x_i|, 1e-3 max|x|) so that variables near zero do
        ''' not set it; the direction survives and the line search keeps its descent guarantee.
        ''' </summary>
        Public Property ScaleWholeStep As Boolean = False

        ''' <summary>
        ''' What the line search accepts. False (the default): a step that reduces the sum of squares of the
        ''' equations as they come. True: also a step that reduces it with each equation divided by the largest entry
        ''' of its row of the Jacobian, the scaling the linear solve already applies, so that an equation carrying a
        ''' large weight doesn't decide alone whether a step is taken. The Newton direction is a descent direction
        ''' for either measure, and convergence is still tested on the equations as they come.
        ''' </summary>
        Public Property ScaleLineSearchRows As Boolean = False

        Public Property Epsilon As Double = Double.NaN

        ''' <summary>
        ''' Size of the diagonal blocks when the Jacobian is block-tridiagonal (the MESH equations of a column, one block
        ''' per stage). Above zero, each Newton step is solved block by block (block Thomas algorithm) whenever the matrix
        ''' really has that structure, at a cost that grows with the number of blocks instead of with the cube of the
        ''' size of the system; otherwise, or if that solve doesn't satisfy the system, the dense LU solve is used.
        ''' </summary>
        Public Property BlockSize As Integer = 0

        Private _Iterations As Integer = 0

        Private fxb As Func(Of Double(), Double())

        Private broydengrad As Double(,)

        Private brentsolver As New BrentOpt.BrentMinimize

        Private tmpx As Double(), tmpdx As Double()

        Private _jacobian As Boolean

        Private dfdx As Func(Of Double(), Double(,))

        Private _error As Double

        Private _jac As Double(,)

        ''' <summary>
        ''' Best point reached by a run that stalled - the step vanished while the residual was
        ''' still above tolerance - together with its residual. Kept so that a ladder in which
        ''' every damping factor stalls can still hand back the least bad of them, which is what
        ''' this solver returned before a stall was allowed to fail its combination.
        ''' </summary>
        Private _stalledX As Double() = Nothing
        Private _stalledResidual As Double = Double.MaxValue

        Public ReadOnly Property Jacobian As Double(,)
            Get
                Return _jac
            End Get
        End Property

        Public ReadOnly Property BuildingJacobian As Boolean
            Get
                Return _jacobian
            End Get
        End Property

        Public ReadOnly Property Iterations As Integer
            Get
                Return _Iterations
            End Get
        End Property

        Sub New()

            brentsolver.DefineFuncDelegate(AddressOf minimizeerror)

        End Sub

        Public Sub Reset()

            _Iterations = 0
            _error = 0.0

        End Sub

        Public Shared Function FindRoots(functionbody As Func(Of Double(), Double()), vars As Double(),
                                         maxits As Integer, tol As Double) As Double()

            Dim newton As New NewtonSolver
            newton.Tolerance = tol
            newton.MaxIterations = maxits

            Return newton.Solve(functionbody, vars)

        End Function

        ''' <summary>
        ''' Solves a system of non-linear equations [f(x) = 0] using newton's method.
        ''' </summary>
        ''' <param name="functionbody">f(x) where x is a vector of double, returns the error values for each x</param>
        ''' <param name="vars">initial values for x</param>
        ''' <returns>vector of variables which solve the equations according to the minimum allowable error value (tolerance).</returns>
        Function Solve(functionbody As Func(Of Double(), Double()), vars As Double()) As Double()

            Dim dfacs As Double() = New Double() {0.1, 0.2, 0.4, 0.6, 0.8, 1.0}
            Dim epsilons As Double() = New Double() {0.000000000001, 0.00000001, 0.0001, 0.001, 0.01, 0.1}

            functionbody = Counted(functionbody)
            ' a relative perturbation of 1e-12 leaves a central difference with about 1e-4 of rounding error, more where
            ' F carries the noise of an inner iteration: start from 1e-6
            If ExpEps Then epsilons = New Double() {0.000001, 0.00000001, 0.0001, 0.001, 0.01, 0.1}

            Dim leave As Boolean = False
            Dim finalx As Double() = vars
            _stalledX = Nothing
            _stalledResidual = Double.MaxValue


            dfdx = Nothing

            If Not Double.IsNaN(Epsilon) Then epsilons = New Double() {Epsilon}

            If ExpDogleg Then
                ' one run with a trust region instead of the ladder of restarts; the ladder stays as the fallback
                For Each eps In epsilons.Take(2)
                    Try
                        Return solve_dogleg(eps, functionbody, vars)
                    Catch exd As ArgumentException
                    End Try
                Next
            End If

            If EnableDamping Then
                For Each d In dfacs
                    If leave Then Exit For
                    For Each eps In epsilons
                        If leave Then Exit For
                        Try
                            finalx = solve_internal(d, eps, functionbody, vars)
                            leave = True
                        Catch ex As ArgumentException
                            'try next parameters
                            Trace("FAIL " & ex.Message)
                        Catch exo As Exception
                            Trace("EXC " & exo.GetType().Name & ": " & exo.Message.Split(ChrW(10))(0))
                            Throw
                        End Try
                    Next
                Next
            Else
                For Each eps In epsilons
                    If leave Then Exit For
                    Try
                        finalx = solve_internal(1.0, eps, functionbody, vars)
                        leave = True
                    Catch ex As ArgumentException
                        'try next parameters
                    End Try
                Next
            End If

            If Not leave Then
                ' Every combination stalled or blew up. A stalled point is the answer this
                ' solver handed back before a stall was allowed to fail its combination, so
                ' prefer the best one seen to failing outright; a run that never stalled has
                ' nothing to offer and still throws.
                If _stalledX IsNot Nothing Then Return _stalledX
                Throw New Exception("Newton Convergence Error")
            End If

            Return finalx

        End Function

        ''' <summary>
        ''' Solves a system of non-linear equations [f(x) = 0] using newton's method.
        ''' </summary>
        ''' <param name="functionbody">f(x) where x is a vector of double, returns the error values for each x</param>
        ''' <param name="vars">initial values for x</param>
        ''' <returns>vector of variables which solve the equations according to the minimum allowable error value (tolerance).</returns>
        Function Solve(functionbody As Func(Of Double(), Double()), functiongradient As Func(Of Double(), Double(,)), vars As Double()) As Double()

            Dim dfacs As Double() = New Double() {0.1, 0.2, 0.4, 0.6, 0.8, 1.0}
            Dim epsilons As Double() = New Double() {0.000000000001, 0.00000001, 0.0001, 0.001, 0.01, 0.1}

            functionbody = Counted(functionbody)
            ' a relative perturbation of 1e-12 leaves a central difference with about 1e-4 of rounding error, more where
            ' F carries the noise of an inner iteration: start from 1e-6
            If ExpEps Then epsilons = New Double() {0.000001, 0.00000001, 0.0001, 0.001, 0.01, 0.1}

            Dim leave As Boolean = False
            Dim finalx As Double() = vars
            _stalledX = Nothing
            _stalledResidual = Double.MaxValue


            dfdx = functiongradient

            ' the perturbation is for a Jacobian built here by finite differences: with the gradient supplied each
            ' of them would repeat the same run
            If Not UseBroydenApproximation Then epsilons = New Double() {epsilons(0)}

            If ExpDogleg Then
                ' one run with a trust region instead of the ladder of restarts; the ladder stays as the fallback
                For Each eps In epsilons.Take(2)
                    Try
                        Return solve_dogleg(eps, functionbody, vars)
                    Catch exd As ArgumentException
                    End Try
                Next
            End If

            If EnableDamping Then
                For Each d In dfacs
                    If leave Then Exit For
                    For Each eps In epsilons
                        If leave Then Exit For
                        Try
                            finalx = solve_internal(d, eps, functionbody, vars)
                            leave = True
                        Catch ex As ArgumentException
                            'try next parameters
                            Trace("FAIL " & ex.Message)
                        Catch exo As Exception
                            Trace("EXC " & exo.GetType().Name & ": " & exo.Message.Split(ChrW(10))(0))
                            Throw
                        End Try
                    Next
                Next
            Else
                For Each eps In epsilons
                    If leave Then Exit For
                    Try
                        finalx = solve_internal(1.0, eps, functionbody, vars)
                        leave = True
                    Catch ex As ArgumentException
                        'try next parameters
                    End Try
                Next
            End If

            If Not leave Then
                ' Every combination stalled or blew up. A stalled point is the answer this
                ' solver handed back before a stall was allowed to fail its combination, so
                ' prefer the best one seen to failing outright; a run that never stalled has
                ' nothing to offer and still throws.
                If _stalledX IsNot Nothing Then Return _stalledX
                Throw New Exception("Newton Convergence Error")
            End If

            Return finalx

        End Function


        ''' <summary>
        ''' Set DWSIM_NEWTON_DAMP_TRACE=1 to watch the line search: the step factor
        ''' it settled on, how many times it had to halve, and whether it ended up
        ''' accepting a step that made the residual worse - which it is allowed to
        ''' do once the factor falls to 1e-4.
        ''' </summary>
        Private Shared ReadOnly _dampTrace As Boolean =
            Environment.GetEnvironmentVariable("DWSIM_NEWTON_DAMP_TRACE") = "1"

        ''' <summary>Armijo sufficient-decrease coefficient for the line search.</summary>
        Private Const ArmijoC1 As Double = 0.0001

        ''' <summary>
        ''' Step factor below which backtracking gives up. Well under the point where the
        ''' residual stops responding, so a direction that is going to work has had its chance.
        ''' </summary>
        Private Const ArmijoMinStep As Double = 0.000001

        ''' <summary>
        ''' Solves a x = b for a block-tridiagonal a with square blocks of size m by the block Thomas algorithm (LU with
        ''' partial pivoting on each block). Returns Nothing when a isn't block-tridiagonal, when a block is singular, or
        ''' when the solution leaves a residual above 1e-9 of b, so that the caller falls back to the dense solve.
        ''' </summary>
        Public Shared Function SolveBlockTridiagonal(a As Double(,), b As Double(), m As Integer) As Double()

            Dim n As Integer = b.Length
            If m <= 0 OrElse n Mod m <> 0 Then Return Nothing
            Dim nb As Integer = n \ m
            If nb < 3 Then Return Nothing

            ' the structure: nothing outside the three diagonal blocks
            For r As Integer = 0 To n - 1
                Dim br As Integer = r \ m
                Dim c0 As Integer = Math.Max(0, br - 1) * m, c1 As Integer = Math.Min(nb - 1, br + 1) * m + m - 1
                For c As Integer = 0 To c0 - 1
                    If a(r, c) <> 0.0 Then Return Nothing
                Next
                For c As Integer = c1 + 1 To n - 1
                    If a(r, c) <> 0.0 Then Return Nothing
                Next
            Next

            Dim MB = MathNet.Numerics.LinearAlgebra.Matrix(Of Double).Build
            Dim VB = MathNet.Numerics.LinearAlgebra.Vector(Of Double).Build
            Dim Blk = Function(bi As Integer, bj As Integer) As MathNet.Numerics.LinearAlgebra.Matrix(Of Double)
                          Dim mat = MB.Dense(m, m)
                          For i As Integer = 0 To m - 1
                              For j As Integer = 0 To m - 1
                                  mat(i, j) = a(bi * m + i, bj * m + j)
                              Next
                          Next
                          Return mat
                      End Function
            Dim Seg = Function(bi As Integer) As MathNet.Numerics.LinearAlgebra.Vector(Of Double)
                          Dim vec = VB.Dense(m)
                          For i As Integer = 0 To m - 1
                              vec(i) = b(bi * m + i)
                          Next
                          Return vec
                      End Function

            Dim Cp(nb - 1) As MathNet.Numerics.LinearAlgebra.Matrix(Of Double)
            Dim dp(nb - 1) As MathNet.Numerics.LinearAlgebra.Vector(Of Double)
            Try
                For i As Integer = 0 To nb - 1
                    Dim Mi = Blk(i, i)
                    Dim di = Seg(i)
                    If i > 0 Then
                        Dim Ai = Blk(i, i - 1)
                        Mi = Mi - Ai * Cp(i - 1)
                        di = di - Ai * dp(i - 1)
                    End If
                    Dim lu = Mi.LU()
                    Dim det = lu.Determinant
                    If det = 0.0 OrElse Double.IsNaN(det) OrElse Double.IsInfinity(det) Then Return Nothing
                    If i < nb - 1 Then Cp(i) = lu.Solve(Blk(i, i + 1))
                    dp(i) = lu.Solve(di)
                Next
            Catch ex As Exception
                Return Nothing
            End Try

            Dim x(n - 1) As Double
            Dim xi = dp(nb - 1)
            For k As Integer = 0 To m - 1
                x((nb - 1) * m + k) = xi(k)
            Next
            For i As Integer = nb - 2 To 0 Step -1
                xi = dp(i) - Cp(i) * xi
                For k As Integer = 0 To m - 1
                    x(i * m + k) = xi(k)
                Next
            Next

            ' the solution has to satisfy the system as the dense solve would
            Dim rmax As Double = 0.0, bmax As Double = 0.0
            For r As Integer = 0 To n - 1
                Dim br As Integer = r \ m
                Dim c0 As Integer = Math.Max(0, br - 1) * m, c1 As Integer = Math.Min(nb - 1, br + 1) * m + m - 1
                Dim sr As Double = -b(r)
                For c As Integer = c0 To c1
                    sr += a(r, c) * x(c)
                Next
                If Double.IsNaN(sr) OrElse Double.IsInfinity(sr) Then Return Nothing
                rmax = Math.Max(rmax, Math.Abs(sr))
                bmax = Math.Max(bmax, Math.Abs(b(r)))
            Next
            If rmax > 0.000000001 * Math.Max(bmax, 1.0E-300) Then Return Nothing

            Return x

        End Function

        Private Function solve_internal(mindamp As Double, epsilon As Double, functionbody As Func(Of Double(), Double()), vars As Double()) As Double()

            fxb = functionbody
            Trace(String.Format(Globalization.CultureInfo.InvariantCulture, "COMBO mindamp={0} eps={1:E0} n={2} tol={3:E1} maxit={4}", mindamp, epsilon, vars.Length, Tolerance, MaxIterations))

            Dim fx(), x(), dx(), dfdx(,), df, fxsum, fxsum0 As Double
            Dim success As Boolean = False

            x = vars.Clone

            dx = x.Clone

            _Iterations = 0

            Do

                If _Iterations = 0 Then
                    fxsum0 = 1.0E+20
                Else
                    fxsum0 = MathEx.Common.SumSqr(fx)
                End If

                _jacobian = False

                fx = fxb.Invoke(x)

                _error = MathEx.Common.SumSqr(fx)
                fxsum = _error

                If fxsum < Tolerance Then
                    Exit Do
                End If

                _jacobian = True

                dfdx = gradient(epsilon, x, fx)

                ' Two-sided equilibration (row + column scaling) before the linear solve. The raw MESH
                ' Jacobian is severely ill-conditioned (cond ~1e8) because equations and variables span
                ' many orders of magnitude (e.g. material-balance rows carry a 1e6 weight, solvent flows
                ' dwarf trace-solute flows). Scaling each row and column to ~unit norm is mathematically
                ' neutral (dx is unchanged) but lets the LU solve recover an accurate Newton direction.
                Dim nrc As Integer = fx.Length
                Dim rscale(nrc - 1), cscale(nrc - 1) As Double
                For r As Integer = 0 To nrc - 1
                    Dim mrow As Double = 0.0
                    For c As Integer = 0 To nrc - 1
                        Dim av = Math.Abs(dfdx(r, c))
                        If av > mrow Then mrow = av
                    Next
                    rscale(r) = If(mrow > 0.0, 1.0 / mrow, 1.0)
                Next
                For c As Integer = 0 To nrc - 1
                    Dim mcol As Double = 0.0
                    For r As Integer = 0 To nrc - 1
                        Dim av = Math.Abs(rscale(r) * dfdx(r, c))
                        If av > mcol Then mcol = av
                    Next
                    cscale(c) = If(mcol > 0.0, 1.0 / mcol, 1.0)
                Next
                Dim ase(nrc - 1, nrc - 1), bse(nrc - 1) As Double
                Dim luSham As MathNet.Numerics.LinearAlgebra.Factorization.LU(Of Double) = Nothing
                For r As Integer = 0 To nrc - 1
                    bse(r) = rscale(r) * fx(r)
                    For c As Integer = 0 To nrc - 1
                        ase(r, c) = rscale(r) * dfdx(r, c) * cscale(c)
                    Next
                Next

                ' solve the equilibrated system for z, then recover dx = C·z
                Dim zsol As Double() = Nothing
                If BlockSize > 0 Then zsol = SolveBlockTridiagonal(ase, bse, BlockSize)
                If zsol Is Nothing Then
                    Dim A = MathNet.Numerics.LinearAlgebra.Matrix(Of Double).Build.DenseOfArray(ase)
                    Dim B = MathNet.Numerics.LinearAlgebra.Vector(Of Double).Build.DenseOfArray(bse)
                    zsol = A.Solve(B).ToArray()
                End If
                For c As Integer = 0 To nrc - 1
                    dx(c) = cscale(c) * zsol(c)
                Next

                'SysLin.rsolve.rmatrixsolve(dfdx, fx, x.Length, dx)

                'If success Then

                If Common.SumSqr(dx) < Tolerance And _Iterations > MaxIterations / 2 Then
                    ' A step this small with the residual still above tolerance is a stall, not a
                    ' solution: the convergence test at the top of the loop already established
                    ' fxsum >= Tolerance, so this branch is only ever reached short of an answer.
                    ' Leaving through Exit Do reported it as success, and the damping ladder in
                    ' Solve() took that at face value and stopped - it never got past its first
                    ' factor, so the larger steps that would have moved the residual were never
                    ' tried. Record the point and fail this combination so the ladder carries on;
                    ' if they all stall, Solve() hands back the best of them rather than throwing.
                    If fxsum < _stalledResidual Then
                        _stalledResidual = fxsum
                        _stalledX = x.Clone()
                    End If
                    Throw New ArgumentException("step vanished with the residual above tolerance")
                End If

                If EnableDamping Then
                    If _Iterations > 5 Then
                        df = df * ExpandFactor
                        If df > 1.0 Then df = 1.0
                    Else
                        df = mindamp
                    End If
                Else
                    df = 1.0#
                End If

                ' Cap the raw Newton step (trust-region-like bound)
                If ScaleWholeStep Then
                    ' one scaling of the whole step, so its direction survives: the largest relative
                    ' change, measured against a floor so that variables near zero do not set it,
                    ' is brought down to MaximumDelta
                    Dim xmax As Double = 0.0
                    For i = 0 To x.Length - 1
                        If Math.Abs(x(i)) > xmax Then xmax = Math.Abs(x(i))
                    Next
                    Dim floor As Double = 0.001 * xmax
                    Dim worst As Double = 0.0
                    For i = 0 To x.Length - 1
                        Dim r As Double = Math.Abs(dx(i)) / Math.Max(Math.Abs(x(i)), floor)
                        If r > worst Then worst = r
                    Next
                    If worst > MaximumDelta Then
                        Dim sc As Double = MaximumDelta / worst
                        For i = 0 To x.Length - 1
                            dx(i) *= sc
                        Next
                    End If
                Else
                    For i = 0 To x.Length - 1
                        If Math.Abs(x(i)) >= 1.0E-20 AndAlso Math.Abs(dx(i) / x(i)) > MaximumDelta Then
                            dx(i) = Math.Sign(dx(i)) * Math.Abs(x(i)) * MaximumDelta
                        End If
                    Next
                End If

                If EnableDamping Then
                    ' Backtracking line search with an Armijo sufficient-decrease test. The step
                    ' factor t starts at the scheduled damping and is halved until the trial point
                    ' buys a reduction in the residual sum-of-squares proportional to how far it
                    ' moved, which is what makes the damped Newton globally convergent on stiff
                    ' systems such as wide-boiling sour-water columns.
                    '
                    ' The test used to be "no worse than before", and that is not the same thing:
                    ' once t has been halved to around 1e-4 the step is too small to move the
                    ' residual at all, so equality satisfied it and a step that achieved nothing
                    ' was accepted. The collapsed t then carried into the next iteration as the
                    ' damping, and since recovery is only a factor of ExpandFactor per iteration
                    ' while any attempt to grow tripped the same escape, the solver sat at 1e-4
                    ' making no progress until it ran out of iterations. Requiring a real decrease
                    ' means a search that cannot find one fails its damping factor instead, and
                    ' the ladder in Solve() moves on to a larger step or a different Jacobian
                    ' perturbation.
                    '
                    ' For the Newton direction, the directional derivative of the merit function
                    ' m = |F|^2/2 is -|F|^2, so the Armijo condition on the sum-of-squares S is
                    ' S(t) <= S * (1 - 2*c1*t). c1 = 1e-4 is the textbook value.
                    Dim xold = x.Clone()
                    Dim t As Double = df
                    Dim tries As Integer = 0
                    Dim accepted As Boolean = False
                    Dim ftrialsum As Double = 0.0
                    _jacobian = False
                    ' the residual with its rows scaled, at the start of the step
                    Dim merit0 As Double = 0.0
                    If ScaleLineSearchRows Then
                        For r As Integer = 0 To nrc - 1
                            merit0 += (rscale(r) * fx(r)) ^ 2
                        Next
                    End If
                    Do
                        For i = 0 To x.Length - 1
                            x(i) = xold(i) - dx(i) * t
                        Next
                        Dim ftrial = fxb.Invoke(x)
                        ftrialsum = MathEx.Common.SumSqr(ftrial)
                        Dim decreased As Boolean = ftrialsum <= fxsum * (1.0 - 2.0 * ArmijoC1 * t)
                        If Not decreased AndAlso ScaleLineSearchRows Then
                            Dim merit As Double = 0.0
                            For r As Integer = 0 To nrc - 1
                                merit += (rscale(r) * ftrial(r)) ^ 2
                            Next
                            decreased = merit <= merit0 * (1.0 - 2.0 * ArmijoC1 * t)
                        End If
                        If decreased Then
                            df = t
                            accepted = True
                            Exit Do
                        End If
                        t *= 0.5
                        tries += 1
                    Loop While tries < 25 AndAlso t > ArmijoMinStep

                    If _dampTrace Then
                        Console.WriteLine("[Damp] iter " & _Iterations.ToString().PadLeft(4) &
                            "  mindamp=" & mindamp.ToString("F2") &
                            "  t=" & t.ToString("E2") & "  backtracks=" & tries &
                            "  |F| " & fxsum.ToString("E3") & " -> " & ftrialsum.ToString("E3") &
                            If(accepted, "", "   DIDN'T DECREASE, combination abandoned"))
                    End If

                    If Not accepted Then
                        ' No step along this direction reduces the residual, so the direction
                        ' itself is no good - an ill-conditioned or badly perturbed Jacobian, or a
                        ' point the per-variable step cap has distorted. Stay where the iteration
                        ' was, record it, and fail this combination so the ladder can try a larger
                        ' damping or a different finite-difference perturbation. If every one of
                        ' them fails, Solve() returns the best point recorded rather than throwing.
                        For i = 0 To x.Length - 1
                            x(i) = xold(i)
                        Next
                        If fxsum < _stalledResidual Then
                            _stalledResidual = fxsum
                            _stalledX = x.Clone()
                        End If
                        Throw New ArgumentException("line search cannot find a decrease")
                    End If
                Else
                    For i = 0 To x.Length - 1
                        x(i) -= dx(i) * df
                    Next
                End If

                'Else

                '    For i = 0 To x.Length - 1
                '        x(i) *= 0.999
                '    Next

                'End If

                ' Shamanskii is a local method: a second step on the same Jacobian only after a Newton step that was taken
                ' whole (no damping, no backtracking), where the linear model has just been shown to hold; elsewhere the
                ' solver does exactly what it did before
                Dim shamTry As Boolean = ExpShamanskii AndAlso UseShamanskii AndAlso (Not ShamLocal OrElse df >= 0.999)
                If shamTry AndAlso _shamPause > 0 Then
                    ' after two rejected extra steps in a row, none for five iterations: where the Jacobian goes stale at
                    ' once (a column that is not converging) every extra step costs evaluations and buys nothing
                    _shamPause -= 1
                    shamTry = False
                End If
                If shamTry Then
                    ' Shamanskii: a second step on the same Jacobian - its equilibrated matrix, factorised once - taken only
                    ' when it lowers the residual; it costs one or two evaluations of F where a new Jacobian costs 2n
                    Dim sPrev As Double = fxsum
                    For shamStep As Integer = 1 To ExpShamM
                    Dim f2 = fxb.Invoke(x)
                    Dim s2 = MathEx.Common.SumSqr(f2)
                    ' a further step on the same Jacobian only while the last one at least halved the residual
                    If shamStep > 1 AndAlso s2 > 0.25 * sPrev Then Exit For
                    sPrev = s2
                    If s2 >= Tolerance AndAlso Not Double.IsNaN(s2) Then
                        Try
                            If luSham Is Nothing Then luSham = MathNet.Numerics.LinearAlgebra.Matrix(Of Double).Build.DenseOfArray(ase).LU()
                            Dim b2(nrc - 1) As Double
                            For r As Integer = 0 To nrc - 1
                                b2(r) = rscale(r) * f2(r)
                            Next
                            Dim z2 = luSham.Solve(MathNet.Numerics.LinearAlgebra.Vector(Of Double).Build.DenseOfArray(b2)).ToArray()
                            Dim d2(nrc - 1) As Double
                            Dim finite As Boolean = True
                            For c As Integer = 0 To nrc - 1
                                d2(c) = cscale(c) * z2(c)
                                If Double.IsNaN(d2(c)) OrElse Double.IsInfinity(d2(c)) Then finite = False
                            Next
                            If finite Then
                                CapStep(x, d2)
                                Dim x2(x.Length - 1) As Double
                                For i = 0 To x.Length - 1
                                    x2(i) = x(i) - d2(i)
                                Next
                                Dim f3 = fxb.Invoke(x2)
                                If MathEx.Common.SumSqr(f3) <= s2 * (1.0 - 2.0 * ArmijoC1) Then
                                    x = x2
                                    If shamStep = 1 Then _shamRejected = 0
                                Else
                                    If shamStep = 1 Then
                                        _shamRejected += 1
                                        If _shamRejected >= 2 Then
                                            _shamPause = 5
                                            _shamRejected = 0
                                        End If
                                    End If
                                    Exit For
                                End If
                            Else
                                Exit For
                            End If
                        Catch exs As Exception
                            Exit For
                        End Try
                    Else
                        Exit For
                    End If
                    Next
                End If

                Trace(String.Format(Globalization.CultureInfo.InvariantCulture, "IT {0} f={1:E4} df={2:E3} sham={3} x={4}", _Iterations, fxsum, df, If(ExpShamanskii, If(shamTry, "try", "skip"), "off"), String.Join(";", x.Select(Function(v) v.ToString("G8", Globalization.CultureInfo.InvariantCulture)))))
                _Iterations += 1

                ' a step taken on the scaled rows can leave the sum of squares as it comes higher than it was
                If _Iterations > 50 And fxsum > fxsum0 And Not ScaleLineSearchRows Then
                    Throw New ArgumentException("not converging")
                End If

                If Double.IsNaN(fxsum) Then
                    Throw New ArgumentException("not converging")
                End If

            Loop Until _Iterations > MaxIterations

            If _Iterations > MaxIterations Then
                Throw New ArgumentException("not converged")
            End If

            If dfdx Is Nothing Then dfdx = gradient(epsilon, x, fx)

            Trace("DONE x=" & String.Join(";", x.Select(Function(v) v.ToString("G8", Globalization.CultureInfo.InvariantCulture))) & " f=" & MathEx.Common.SumSqr(fx).ToString("E3", Globalization.CultureInfo.InvariantCulture))
            _jac = dfdx

            Return x

        End Function

        Private Function gradient(epsilon As Double, ByVal x() As Double, fx() As Double) As Double(,)

            Dim f1(), f2() As Double
            Dim g(x.Length - 1, x.Length - 1), x1(x.Length - 1), x2(x.Length - 1), dx(x.Length - 1), xbr(x.Length - 1), fbr(x.Length - 1) As Double
            Dim i, j, k, n As Integer

            n = x.Length - 1

            If UseBroydenApproximation Then

                If broydengrad Is Nothing Then broydengrad = g.Clone()

                If _Iterations = 0 Then
                    For i = 0 To n
                        For j = 0 To n
                            If i = j Then broydengrad(i, j) = 1.0 Else broydengrad(i, j) = 0.0
                        Next
                    Next
                    Broyden.broydn(n, x, fx, dx, xbr, fbr, broydengrad, 0)
                Else
                    Broyden.broydn(n, x, fx, dx, xbr, fbr, broydengrad, 1)
                End If

                Return broydengrad

            Else

                If dfdx IsNot Nothing Then

                    g = dfdx.Invoke(x)

                Else

                    For i = 0 To x.Length - 1
                        For j = 0 To x.Length - 1
                            If i <> j Then
                                x1(j) = x(j)
                                x2(j) = x(j)
                            Else
                                If x(j) = 0.0# Then
                                    x1(j) = epsilon
                                    x2(j) = 2 * epsilon
                                Else
                                    x1(j) = x(j) * (1 - epsilon)
                                    x2(j) = x(j) * (1 + epsilon)
                                End If
                            End If
                        Next
                        f1 = fxb.Invoke(x1)
                        f2 = fxb.Invoke(x2)
                        For k = 0 To x.Length - 1
                            g(k, i) = (f2(k) - f1(k)) / (x2(i) - x1(i))
                        Next
                    Next

                End If

            End If

            Return g

        End Function

        Public Function minimizeerror(ByVal t As Double) As Double

            Dim tmpx0 As Double() = tmpx.Clone

            For i = 0 To tmpx.Length - 1
                tmpx0(i) -= tmpdx(i) * t
            Next

            Dim abssum0 = MathEx.Common.SumSqr(fxb.Invoke(tmpx0))
            If Double.IsNaN(abssum0) Then abssum0 = 1.0E+20
            Return abssum0

        End Function

    End Class

    Public Class NewtonSolver_Old

        Public Property Tolerance As Double = 0.0001

        Public Property MaxIterations As Integer = 1000

        Public Property EnableDamping As Boolean = True

        Private _Iterations As Integer = 0

        Private fxb As Func(Of Double(), Double())

        Private brentsolver As New BrentOpt.BrentMinimize

        Private tmpx As Double(), tmpdx As Double()

        Private _error As Double

        Public ReadOnly Property Iterations
            Get
                Return _Iterations
            End Get
        End Property

        Sub New()

            brentsolver.DefineFuncDelegate(AddressOf minimizeerror)

        End Sub

        ''' <summary>
        ''' Solves a system of non-linear equations [f(x) = 0] using newton's method.
        ''' </summary>
        ''' <param name="functionbody">f(x) where x is a vector of double, returns the error values for each x</param>
        ''' <param name="vars">initial values for x</param>
        ''' <returns>vector of variables which solve the equations according to the minimum allowable error value (tolerance).</returns>
        Function Solve(functionbody As Func(Of Double(), Double()), vars As Double()) As Double()

            Dim minimaldampings As Double() = New Double() {1.0E-20, 0.000000000000001, 0.0000000001, 0.00001, 0.0001, 0.001, 0.01, 0.1}
            Dim epsilons As Double() = New Double() {0.0000000001, 0.000000001, 0.00000001, 0.0000001, 0.000001, 0.00001, 0.0001, 0.001, 0.01, 0.1}

            Dim leave As Boolean = False
            Dim finalx As Double() = vars

            If EnableDamping Then
                For Each mindamp In minimaldampings
                    If leave Then Exit For
                    For Each eps In epsilons
                        If leave Then Exit For
                        Try
                            finalx = solve_internal(mindamp, eps, functionbody, vars)
                            leave = True
                        Catch ex As ArgumentException
                            'try next parameters
                        End Try
                    Next
                Next
            Else
                For Each eps In epsilons
                    If leave Then Exit For
                    Try
                        finalx = solve_internal(1.0, eps, functionbody, vars)
                        leave = True
                    Catch ex As ArgumentException
                        'try next parameters
                    End Try
                Next
            End If

            If Not leave Then Throw New Exception("newton convergence error")

            Return finalx

        End Function

        Private Function solve_internal(mindamp As Double, epsilon As Double, functionbody As Func(Of Double(), Double()), vars As Double()) As Double()

            fxb = functionbody

            Dim fx(), x(), dx(), dfdx(,), df, fxsum, fxsum0 As Double
            Dim success As Boolean = False

            x = vars.Clone

            dx = x.Clone

            _Iterations = 0

            Do

                If _Iterations = 0 Then
                    fxsum0 = 1.0E+20
                Else
                    fxsum0 = MathEx.Common.SumSqr(fx)
                End If

                fx = fxb.Invoke(x)

                _error = MathEx.Common.SumSqr(fx)
                fxsum = _error

                If Common.SumSqr(fx) < Tolerance Then Exit Do

                dfdx = gradient(epsilon, x)

                success = SysLin.rsolve.rmatrixsolve(dfdx, fx, x.Length, dx)

                If success Then

                    'this call to the brent solver calculates the damping factor which minimizes the error (fval).

                    If EnableDamping Then

                        tmpx = x.Clone
                        tmpdx = dx.Clone
                        brentsolver.brentoptimize(mindamp, 1.0, mindamp / 10.0#, df)

                    Else

                        df = 1.0#

                    End If

                    For i = 0 To x.Length - 1
                        x(i) -= dx(i) * df
                    Next

                Else

                    For i = 0 To x.Length - 1
                        x(i) *= 0.999
                    Next

                End If

                _Iterations += 1

                If _Iterations > 50 And fxsum > fxsum0 Then
                    Throw New ArgumentException("not converging")
                End If

                If Double.IsNaN(fxsum) Then
                    Throw New ArgumentException("not converging")
                End If

            Loop Until _Iterations > MaxIterations

            If _Iterations > MaxIterations Then
                Throw New ArgumentException("not converged")
            End If

            Return x

        End Function

        Private Function gradient(epsilon As Double, ByVal x() As Double) As Double(,)

            Dim f1(), f2() As Double
            Dim g(x.Length - 1, x.Length - 1), x2(x.Length - 1) As Double
            Dim i, j, k As Integer

            f1 = fxb.Invoke(x)
            For i = 0 To x.Length - 1
                For j = 0 To x.Length - 1
                    If i <> j Then
                        x2(j) = x(j)
                    Else
                        If x(j) = 0.0# Then
                            x2(j) = epsilon
                        Else
                            x2(j) = x(j) * (1 + epsilon)
                        End If
                    End If
                Next
                f2 = fxb.Invoke(x2)
                For k = 0 To x.Length - 1
                    g(k, i) = (f2(k) - f1(k)) / (x2(i) - x(i))
                Next
            Next

            Return g

        End Function

        Public Function minimizeerror(ByVal t As Double) As Double

            Dim tmpx0 As Double() = tmpx.Clone

            For i = 0 To tmpx.Length - 1
                tmpx0(i) -= tmpdx(i) * t
            Next

            Dim abssum0 = MathEx.Common.SumSqr(fxb.Invoke(tmpx0))
            If Double.IsNaN(abssum0) Then abssum0 = 1.0E+20
            Return abssum0

        End Function

    End Class


End Namespace