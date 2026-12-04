'    Anderson acceleration (type II) of a fixed-point iteration on a composition vector.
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

Namespace PropertyPackages.Auxiliary.FlashAlgorithms

    ''' <summary>
    ''' Anderson acceleration, type II (Walker and Ni 2011), of x -> g(x) where x is a mole-fraction vector: Push each
    ''' iterate and its image, Next returns the mixed iterate - the image combination whose residual is the least-squares
    ''' smallest over the last m differences, kept positive and normalised - or Nothing while there is no history.
    ''' A residual that grows by more than twice the last one clears the history.
    ''' </summary>
    Public Class AndersonMixer

        Private ReadOnly _m As Integer
        Private ReadOnly _xs As New List(Of Double())
        Private ReadOnly _gs As New List(Of Double())
        Private _lastNorm As Double = Double.MaxValue

        Public Sub New(Optional depth As Integer = 3)
            _m = Math.Max(1, depth)
        End Sub

        Private Shared Function Norm(v As Double()) As Double
            Dim s As Double = 0.0
            For Each e In v
                s += e * e
            Next
            Return Math.Sqrt(s)
        End Function

        Public Sub Push(x As Double(), gx As Double())
            Dim f(x.Length - 1) As Double
            For i = 0 To x.Length - 1
                f(i) = gx(i) - x(i)
            Next
            Dim nf = Norm(f)
            If Double.IsNaN(nf) OrElse nf > 2.0 * _lastNorm Then
                _xs.Clear()
                _gs.Clear()
            End If
            _lastNorm = nf
            _xs.Add(x.Clone())
            _gs.Add(gx.Clone())
            If _xs.Count > _m + 1 Then
                _xs.RemoveAt(0)
                _gs.RemoveAt(0)
            End If
        End Sub

        Public Function [Next]() As Double()

            Dim k = _xs.Count - 1
            If k < 1 Then Return Nothing
            Dim n = _xs(0).Length

            ' residuals and the differences of residuals and of images
            Dim f(k)() As Double
            For j = 0 To k
                f(j) = New Double(n - 1) {}
                For i = 0 To n - 1
                    f(j)(i) = _gs(j)(i) - _xs(j)(i)
                Next
            Next
            Dim dF(k - 1)(), dG(k - 1)() As Double
            For j = 0 To k - 1
                dF(j) = New Double(n - 1) {}
                dG(j) = New Double(n - 1) {}
                For i = 0 To n - 1
                    dF(j)(i) = f(j + 1)(i) - f(j)(i)
                    dG(j)(i) = _gs(j + 1)(i) - _gs(j)(i)
                Next
            Next

            ' normal equations (dF' dF + lambda I) gamma = dF' f_k, lambda for rank-deficient differences
            Dim A(k - 1, k - 1), b(k - 1) As Double
            Dim tr As Double = 0.0
            For p = 0 To k - 1
                For q = 0 To k - 1
                    Dim s As Double = 0.0
                    For i = 0 To n - 1
                        s += dF(p)(i) * dF(q)(i)
                    Next
                    A(p, q) = s
                Next
                tr += A(p, p)
                Dim sb As Double = 0.0
                For i = 0 To n - 1
                    sb += dF(p)(i) * f(k)(i)
                Next
                b(p) = sb
            Next
            If tr <= 0.0 OrElse Double.IsNaN(tr) Then Return Nothing
            For p = 0 To k - 1
                A(p, p) += 0.0000000001 * tr
            Next
            Dim gamma = SolveSmall(A, b, k)
            If gamma Is Nothing Then Return Nothing

            Dim xn(n - 1) As Double
            Dim sum As Double = 0.0
            For i = 0 To n - 1
                Dim v = _gs(k)(i)
                For j = 0 To k - 1
                    v -= gamma(j) * dG(j)(i)
                Next
                If Double.IsNaN(v) OrElse Double.IsInfinity(v) Then Return Nothing
                ' a mole fraction stays positive: a mixed value below zero takes a tenth of the plain image
                If v <= 0.0 Then v = 0.1 * _gs(k)(i)
                xn(i) = v
                sum += v
            Next
            If sum <= 0.0 Then Return Nothing
            For i = 0 To n - 1
                xn(i) /= sum
            Next
            Return xn

        End Function

        Private Shared Function SolveSmall(A As Double(,), b As Double(), k As Integer) As Double()
            Dim M(k - 1, k) As Double
            For p = 0 To k - 1
                For q = 0 To k - 1
                    M(p, q) = A(p, q)
                Next
                M(p, k) = b(p)
            Next
            For c = 0 To k - 1
                Dim piv = c
                For r = c + 1 To k - 1
                    If Math.Abs(M(r, c)) > Math.Abs(M(piv, c)) Then piv = r
                Next
                If M(piv, c) = 0.0 Then Return Nothing
                If piv <> c Then
                    For q = 0 To k
                        Dim t = M(c, q) : M(c, q) = M(piv, q) : M(piv, q) = t
                    Next
                End If
                For r = c + 1 To k - 1
                    Dim fct = M(r, c) / M(c, c)
                    For q = c To k
                        M(r, q) -= fct * M(c, q)
                    Next
                Next
            Next
            Dim x(k - 1) As Double
            For r = k - 1 To 0 Step -1
                Dim s = M(r, k)
                For q = r + 1 To k - 1
                    s -= M(r, q) * x(q)
                Next
                x(r) = s / M(r, r)
            Next
            Return x
        End Function

    End Class

End Namespace
