using LinearAlgebra
import SpecialFunctions: erfc
export makeLinearPP, makeCubicPP, makeCubicPP!, C2, C2Hyman89, C2HymanNonNegative, C2MP, C2MP2, Bessel, HuynRational, VanAlbada, VanLeer, FritschButland, Brodlie, Hermite, Fukasawa
export CubicSplineNatural, CubicSplineNotAKnot
export Natural, NotAKnot, FirstDifference, FirstDerivative, SecondDerivative
abstract type DerivativeKind end
struct C2 <: DerivativeKind end
struct C2Hyman89 <: DerivativeKind end
struct C2HymanNonNegative <: DerivativeKind end
struct C2MP <: DerivativeKind end
struct C2MP2 <: DerivativeKind end
"The schemes starting from the C2 spline, possibly adjusting its first derivatives."
const C2Kind = Union{C2, C2Hyman89, C2HymanNonNegative, C2MP, C2MP2}
@enum PPBoundary NOT_A_KNOT = 0 FIRST_DERIVATIVE = 1 SECOND_DERIVATIVE = 2 FIRST_DIFFERENCE = 3

abstract type BoundaryCondition end
"The second derivative at the end-point is `value`."
struct SecondDerivative{T} <: BoundaryCondition
	value::T
end
"The first derivative at the end-point is `value`."
struct FirstDerivative{T} <: BoundaryCondition
	value::T
end
"The first derivative at the end-point is the slope of the first (or last) segment."
struct FirstDifference <: BoundaryCondition end
"The third derivative is continuous at the second (or penultimate) knot. For C1 schemes, the derivative of the parabola through the three end points."
struct NotAKnot <: BoundaryCondition end
"Natural boundary condition: the second derivative at the end-point is zero."
Natural() = SecondDerivative(0)

boundaryPair(bc::SecondDerivative, ::Type{T}) where {T} = (SECOND_DERIVATIVE, T(bc.value))
boundaryPair(bc::FirstDerivative, ::Type{T}) where {T} = (FIRST_DERIVATIVE, T(bc.value))
boundaryPair(::FirstDifference, ::Type{T}) where {T} = (FIRST_DIFFERENCE, zero(T))
boundaryPair(::NotAKnot, ::Type{T}) where {T} = (NOT_A_KNOT, zero(T))

abstract type LimiterDerivative <: DerivativeKind end

"Type of the coefficients of a spline whose values, knots and derivatives are of the given types: for example dual numbers if any of those are."
function coefficientType(types::Type...)
	V = promote_type(types...)
	return typeof(oneunit(V) / oneunit(V))
end
"Type of the values imposed by a boundary condition or a scheme, `Union{}` if there are none."
imposedType(::Union{BoundaryCondition, DerivativeKind}) = Union{}
imposedType(bc::Union{FirstDerivative, SecondDerivative}) = typeof(bc.value)
"`y` with elements of type `V`, without copy if they already are."
convertValues(::Type{V}, y::AbstractArray) where {V} = convert(AbstractArray{V}, y)

"The derivative at each knot is passed as parameter."
struct Hermite{T} <: LimiterDerivative
	b::Vector{T} #derivative values
end
imposedType(::Hermite{T}) where {T} = T
"The derivative at each knot is such that the incidence angle and the reflecting angle are equal as in  Fukasawa et al (2011) 'Model-free implied volatility: from surface to index'."
struct Fukasawa <: LimiterDerivative end
"The derivative at each knot is the one of the 3-points parabola."
struct Bessel <: LimiterDerivative end
"The derivative at each knot is based on the rational limiter of Huyn. In particular it preserves monotonicity."
struct HuynRational <: LimiterDerivative end
struct VanLeer <: LimiterDerivative end
struct VanAlbada <: LimiterDerivative end
"Fritsch Butland 1980"
struct FritschButland <: LimiterDerivative end
"Fritch Butland 1984"
struct Brodlie <: LimiterDerivative end



function makeLinearPP(x::AbstractArray{TX}, y::AbstractArray{T}; extrapolation::PPExtrapolation = LinearAutoExtrapolation()) where {T, TX}
	V = coefficientType(T, TX)
	pp = PP(2, V, TX, length(y), extrapolation = extrapolation)
	computeLinearPP(pp, x, convertValues(V, y))
	return pp
end

function computeLinearPP(pp::PP{N, T, TX}, x::AbstractArray{TX}, y::AbstractArray{T}) where {N, T, TX}
	n = length(x)
	fill!(pp.b, zero(T))
	# two identical knots define a constant
	if n > 2 || (n == 2 && abs(x[2] - x[1]) > eps(TX))
		for i ∈ 1:n-1
			pp.b[i] = (y[i+1] - y[i]) / (x[i+1] - x[i])
		end
		pp.b[n] = pp.b[n-1]
	end
	fill!(pp.c, zero(T))
	pp.a[1:end] = y
	pp.x[1:end] = x
end

"Coefficients of degree 2 and 3 of the cubic pieces, given the slopes `S` and lengths `dx` of the segments, and the first derivatives `b` at the knots."
function fillCubicCoefficients!(c::AbstractMatrix, b::AbstractArray, S::AbstractArray, dx::AbstractArray)
	for i ∈ eachindex(S)
		Si, dxi = S[i], dx[i] #read first, as S may be stored in c
		c[i, 1] = (3 * Si - b[i+1] - 2 * b[i]) / dxi
		c[i, 2] = (b[i+1] + b[i] - 2 * Si) / (dxi^2)
	end
end

CubicSplineNatural(x::AbstractArray{TX}, y::AbstractArray{T}; extrapolation::PPExtrapolation = LinearAutoExtrapolation()) where {TX, T} =
	makeCubicPP(x, y, SECOND_DERIVATIVE, zero(T), SECOND_DERIVATIVE, zero(T), C2(), extrapolation = extrapolation)

CubicSplineNotAKnot(x::AbstractArray{TX}, y::AbstractArray{T}; extrapolation::PPExtrapolation = LinearAutoExtrapolation()) where {TX, T} =
	makeCubicPP(x, y, NOT_A_KNOT, zero(T), NOT_A_KNOT, zero(T), C2(), extrapolation = extrapolation)

"""
	makeCubicPP(x, y, kind = C2(); left = Natural(), right = Natural(), extrapolation = LinearAutoExtrapolation())

Cubic spline interpolating `y` at the knots `x`. The first derivatives at the knots are computed according to `kind`.
The boundary conditions `left` and `right` are one of `Natural()`, `NotAKnot()`, `FirstDifference()`, `FirstDerivative(value)`, `SecondDerivative(value)`.
"""
function makeCubicPP(
	x::AbstractArray{TX},
	y::AbstractArray{T},
	kind::DerivativeKind = C2();
	left::BoundaryCondition = Natural(),
	right::BoundaryCondition = Natural(),
	extrapolation::PPExtrapolation = LinearAutoExtrapolation(),
) where {T, TX}
	V = coefficientType(T, TX, imposedType(left), imposedType(right))
	leftBoundary, leftValue = boundaryPair(left, V)
	rightBoundary, rightValue = boundaryPair(right, V)
	return makeCubicPP(x, y, leftBoundary, leftValue, rightBoundary, rightValue, kind, extrapolation = extrapolation)
end

function makeCubicPP(
	x::AbstractArray{TX},
	y::AbstractArray{T},
	leftBoundary::PPBoundary,
	leftValue::Real,
	rightBoundary::PPBoundary,
	rightValue::Real,
	kind::DerivativeKind;
	extrapolation::PPExtrapolation = LinearAutoExtrapolation(),
) where {T, TX}
	V = coefficientType(T, TX, typeof(leftValue), typeof(rightValue), imposedType(kind))
	pp = PP(3, V, TX, length(y), extrapolation = extrapolation)
	computePP(pp, x, y, leftBoundary, V(leftValue), rightBoundary, V(rightValue), kind)
	return pp
end

"""
	makeCubicPP!(pp, x, y, kind = C2(); left = Natural(), right = Natural())

Same as [`makeCubicPP`](@ref), but overwrites the cubic spline `pp` instead of creating a new one. It does not allocate any memory.
`pp` must have as many knots as `x`, for example it is the result of a previous `makeCubicPP`, or `PP(3, Float64, Float64, length(x))`.
Its extrapolation is unchanged. Returns `pp`.
"""
function makeCubicPP!(
	pp::PP{3, V},
	x::AbstractArray{TX},
	y::AbstractArray{T},
	kind::DerivativeKind = C2();
	left::BoundaryCondition = Natural(),
	right::BoundaryCondition = Natural(),
) where {V, T, TX}
	W = coefficientType(T, TX, imposedType(left), imposedType(right), imposedType(kind))
	if promote_type(V, W) !== V
		throw(ArgumentError("the coefficients of pp are of type $V, which can not hold the ones of this spline, of type $W"))
	end
	leftBoundary, leftValue = boundaryPair(left, V)
	rightBoundary, rightValue = boundaryPair(right, V)
	computePP(pp, x, y, leftBoundary, leftValue, rightBoundary, rightValue, kind)
	return pp
end

"Lengths of the segments between the knots `x`, computed on demand."
struct SegmentLengths{TX, VX <: AbstractArray{TX}} <: AbstractVector{TX}
	x::VX
end
Base.size(dx::SegmentLengths) = (length(dx.x) - 1,)
Base.@propagate_inbounds Base.getindex(dx::SegmentLengths, i::Int) = dx.x[i+1] - dx.x[i]

#The temporary values are stored in pp: the slopes in the first column of c, and the pivots of the system of equations in the second.
function computePP(
	pp::PP{3, T},
	x::AbstractArray,
	y::AbstractArray,
	leftBoundary::PPBoundary,
	leftValue::T,
	rightBoundary::PPBoundary,
	rightValue::T,
	kind::DerivativeKind,
) where {T}
	if !(length(pp) == length(x) == length(y))
		throw(DimensionMismatch("the spline, x and y must have the same length, got $(length(pp)), $(length(x)) and $(length(y))"))
	end
	copyto!(pp.x, x)
	copyto!(pp.a, y)
	n = length(pp.x)
	if n <= 2
		computeLinearPP(pp, pp.x, pp.a)
		return
	end

	dx = SegmentLengths(pp.x)
	S = view(pp.c, :, 1)
	for i ∈ eachindex(S)
		S[i] = (pp.a[i+1] - pp.a[i]) / dx[i]
	end
	system = SweptSystem(view(pp.c, :, 2), dx, leftBoundary, rightBoundary)
	knotDerivatives!(pp.b, system, kind, pp.a, dx, S, leftBoundary, leftValue, rightBoundary, rightValue)
	fillCubicCoefficients!(pp.c, pp.b, S, dx)
	return
end

"""
With three knots and not-a-knot on both sides, the two conditions are the same: any cubic through the three points is a solution.
The parabola is selected, by imposing its derivative at the last knot instead of the second condition.
"""
isParabola(n::Int, leftBoundary::PPBoundary, rightBoundary::PPBoundary) = n == 3 && leftBoundary == NOT_A_KNOT && rightBoundary == NOT_A_KNOT

"Derivative at the last knot of the parabola through the last three points."
lastParabolaDerivative(dx::AbstractArray, S::AbstractArray) = ((2 * dx[end] + dx[end-1]) * S[end] - dx[end] * S[end-1]) / (dx[end-1] + dx[end])

"Coefficients `(lower, middle, upper)` of the equation `i` of the tridiagonal system for the first derivatives at the knots of a C2 spline."
@inline function derivativeEquation(i::Int, dx::AbstractArray{TX}, leftBoundary::PPBoundary, rightBoundary::PPBoundary) where {TX}
	n = length(dx) + 1
	if 1 < i < n
		return dx[i], 2 * (dx[i] + dx[i-1]), dx[i-1]
	elseif i == 1
		if leftBoundary == NOT_A_KNOT
			return zero(TX), dx[2] * (dx[2] + dx[1]), (dx[2] + dx[1]) * (dx[2] + dx[1])
		elseif leftBoundary == SECOND_DERIVATIVE
			return zero(TX), 2 * one(TX), one(TX)
		end
	else
		if rightBoundary == NOT_A_KNOT && !isParabola(n, leftBoundary, rightBoundary)
			return -(dx[n-1] + dx[n-2]) * (dx[n-1] + dx[n-2]), -dx[n-2] * (dx[n-2] + dx[n-1]), zero(TX)
		elseif rightBoundary == SECOND_DERIVATIVE
			return one(TX), 2 * one(TX), zero(TX)
		end
	end
	return zero(TX), one(TX), zero(TX) #the first derivative is known
end

"""
Factorized system of equations for the first derivatives at the knots, to be solved for many sets of values.
It depends only on the knots and the type of boundary, not on the values.
"""
derivativeSystem(::LimiterDerivative, dx::AbstractArray, leftBoundary::PPBoundary, rightBoundary::PPBoundary) = nothing

function derivativeSystem(::C2Kind, dx::AbstractArray, leftBoundary::PPBoundary, rightBoundary::PPBoundary)
	n = length(dx) + 1
	equations = [derivativeEquation(i, dx, leftBoundary, rightBoundary) for i ∈ 1:n]
	return lu(LinearAlgebra.Tridiagonal([e[1] for e in equations[2:n]], [e[2] for e in equations], [e[3] for e in equations[1:n-1]]))
end

"System of equations for the first derivatives at the knots, to be solved once without allocating: the elimination is performed along with the resolution."
struct SweptSystem{VP <: AbstractVector, VX <: AbstractVector}
	pivots::VP #temporary storage, one per segment
	dx::VX
	leftBoundary::PPBoundary
	rightBoundary::PPBoundary
end

#Gaussian elimination without pivoting: for increasing knots, the pivots do not vanish, whichever the boundary conditions.
function LinearAlgebra.ldiv!(system::SweptSystem, b::AbstractVector{T}) where {T}
	pivots, dx = system.pivots, system.dx
	n = length(b)
	_, middle, upper = derivativeEquation(1, dx, system.leftBoundary, system.rightBoundary)
	pivot = T(middle)
	for i ∈ 2:n
		pivots[i-1] = pivot
		lower, middle, nextUpper = derivativeEquation(i, dx, system.leftBoundary, system.rightBoundary)
		factor = lower / pivot
		pivot = T(middle - factor * upper)
		b[i] -= factor * b[i-1]
		upper = nextUpper
	end
	b[n] /= pivot
	for i ∈ n-1:-1:1
		_, _, upper = derivativeEquation(i, dx, system.leftBoundary, system.rightBoundary)
		b[i] = (b[i] - upper * b[i+1]) / pivots[i]
	end
	return b
end

"First derivatives `b` at three knots or more, given the values `y`, and the slopes `S` and lengths `dx` of the segments."
function knotDerivatives!(
	b::AbstractArray{T},
	system,
	kind::C2Kind,
	y::AbstractArray{T},
	dx::AbstractArray,
	S::AbstractArray{T},
	leftBoundary::PPBoundary,
	leftValue::T,
	rightBoundary::PPBoundary,
	rightValue::T,
) where {T}
	n = length(b)
	for i ∈ 2:n-1
		b[i] = 3 * (dx[i] * S[i-1] + dx[i-1] * S[i])
	end
	if leftBoundary == NOT_A_KNOT
		b[1] = S[1] * dx[2] * (2 * dx[2] + 3 * dx[1]) + S[2] * dx[1]^2
	elseif leftBoundary == FIRST_DERIVATIVE
		b[1] = leftValue
	elseif leftBoundary == FIRST_DIFFERENCE
		b[1] = S[1]
	elseif leftBoundary == SECOND_DERIVATIVE
		b[1] = 3 * S[1] - leftValue * dx[1] / 2
	end
	if isParabola(n, leftBoundary, rightBoundary)
		b[n] = lastParabolaDerivative(dx, S)
	elseif rightBoundary == NOT_A_KNOT
		b[n] = -S[n-2] * dx[n-1]^2 - S[n-1] * dx[n-2] * (3 * dx[n-1] + 2 * dx[n-2])
	elseif rightBoundary == FIRST_DERIVATIVE
		b[n] = rightValue
	elseif rightBoundary == FIRST_DIFFERENCE
		b[n] = S[n-1]
	elseif rightBoundary == SECOND_DERIVATIVE
		b[n] = 3 * S[n-1] + rightValue * dx[n-1] / 2
	end
	ldiv!(system, b)
	filterSlope(kind, y, b, dx, S)
	return b
end

function knotDerivatives!(
	b::AbstractArray{T},
	system,
	limiter::LimiterDerivative,
	y::AbstractArray{T},
	dx::AbstractArray,
	S::AbstractArray{T},
	leftBoundary::PPBoundary,
	leftValue::T,
	rightBoundary::PPBoundary,
	rightValue::T,
) where {T}
	n = length(b)
	fillDerivativeEstimate(limiter, dx, S, b)
	if leftBoundary == NOT_A_KNOT
		#derivative of the parabola through the first three points
		b[1] = ((2 * dx[1] + dx[2]) * S[1] - dx[1] * S[2]) / (dx[1] + dx[2])
	elseif leftBoundary == FIRST_DIFFERENCE
		b[1] = S[1]
	elseif leftBoundary == FIRST_DERIVATIVE
		b[1] = leftValue
	elseif leftBoundary == SECOND_DERIVATIVE
		b[1] = (-leftValue / 2 * dx[1] - b[2] + 3 * S[1]) / 2
	end
	if rightBoundary == NOT_A_KNOT
		b[n] = lastParabolaDerivative(dx, S)
	elseif rightBoundary == FIRST_DERIVATIVE
		b[n] = rightValue
	elseif rightBoundary == FIRST_DIFFERENCE
		b[n] = S[n-1]
	elseif rightBoundary == SECOND_DERIVATIVE
		b[n] = (rightValue * dx[n-1] + 6 * S[n-1] - 2 * b[n-1]) / 4
	end
	return b
end



function filterSlope(kind::C2, y::AbstractArray{T}, b::AbstractArray{T}, dx::AbstractArray{TX}, S::AbstractArray{T}) where {T, TX}
	#do nothing
end


function filterSlope(kind::C2MP, y::AbstractArray{T}, b::AbstractArray{T}, dx::AbstractArray{TX}, S::AbstractArray{T}) where {T, TX}
	n = length(y)
	if S[1] > 0
		b[1] = min(max(0, b[1]), 3 * S[1])
	else
		b[1] = max(min(0, b[1]), 3 * S[1])
	end
	if S[n-1] > 0
		b[n] = min(max(0, b[n]), 3 * S[n-1])
	else
		b[n] = max(min(0, b[n]), 3 * S[n-1])
	end

	for i ∈ 2:n-1
		Sim = S[i-1]
		Sip = S[i]
		if Sim * Sip <= 0
			b[i] = 0
		elseif Sim > 0 && Sip > 0
			b[i] = min(max(0, b[i]), 3 * min(Sim, Sip))
		else
			b[i] = max(min(0, b[i]), 3 * max(Sim, Sip))
		end
	end
end

minmod(s::T, t::T) where {T} = s * t <= 0 ? zero(T) : sign(s) * min(abs(s), abs(t))


function filterSlope(kind::C2MP2, y::AbstractArray{T}, b::AbstractArray{T}, dx::AbstractArray{TX}, S::AbstractArray{T}) where {T, TX}
	#r = s/t and G = t*g(r)
	n = length(y)
	b[1] = minmod(b[1], 3 * S[1])
	b[n] = minmod(b[n], 3 * S[n-1])

	for i ∈ 2:n-1
		Sim = S[i-1]
		Sip = S[i]
		lowerBound = minmod(Sim, Sip)
		upperBound = (sign(Sim) + sign(Sip)) / 2 * min(max(abs(Sim), abs(Sip)), 3 * min(abs(Sim), abs(Sip)))
		b[i] = clamp(b[i], min(lowerBound, upperBound), max(lowerBound, upperBound))
	end
end


function filterSlope(kind::C2HymanNonNegative, y::AbstractArray{T}, b::AbstractArray{T}, dx::AbstractArray{TX}, S::AbstractArray{T}) where {T, TX}
	n = length(y)
	tau0 = sign(y[1])
	#Warning the paper (3.3) is wrong as it does not obey (3.1)
	b[1] = tau0 * max(-3 * tau0 * y[1] / dx[1], tau0 * b[1])
	for i ∈ 2:n-1
		taui = sign(y[i])
		b[i] = taui * min(3 * taui * y[i] / dx[i-1], max(-3 * taui * y[i] / dx[i], taui * b[i]))
	end
	taun = sign(y[n])
	b[n] = taun * min(3 * taun * y[n] / dx[n-1], taun * b[n])
end

function filterSlope(kind::C2Hyman89, y::AbstractArray{T}, b::AbstractArray{T}, dx::AbstractArray{TX}, S::AbstractArray{T}) where {T, TX}
	n = length(y)
	tmp = b

	local correction, pm, pu, pd, M
	if (tmp[1] * S[1]) > 0
		correction = sign(tmp[1]) * min(abs(tmp[1]), abs(3 * S[1]))
	else
		correction = zero(T)
	end
	tmp[1] = correction
	for i ∈ 2:n-1
		pm = ((S[i-1] * dx[i]) + (S[i] * dx[i-1])) / (dx[i-1] + dx[i])
		M = 3 * min(min(abs(S[i]), abs(S[i-1])), abs(pm))
		if i > 2
			if ((S[i-1] - S[i-2]) * (S[i] - S[i-1])) > 0
				pd = ((S[i-1] * ((2 * dx[i-1]) + dx[i-2])) - (S[i-2] * dx[i-1])) / (dx[i-2] + dx[i-1])
				if (pm * pd) > 0 && (pm * (S[i-1] - S[i-2])) > 0
					M = max(M, 3 * min(abs(pm), abs(pd)) / 2)
				end
			end
		end
		if i < (n - 1)
			if ((S[i] - S[i-1]) * (S[i+1] - S[i])) > 0
				pu = ((S[i] * ((2 * dx[i]) + dx[i+1])) - (S[i+1] * dx[i])) / (dx[i] + dx[i+1])
				if ((pm * pu) > 0) && ((-pm * (S[i] - S[i-1])) > 0)
					M = max(M, 3 * min(abs(pm), abs(pu)) / 2)
				end
			end
		end
		if (tmp[i] * pm) > 0
			correction = sign(tmp[i]) * min(abs(tmp[i]), M)
		else
			correction = zero(T)
		end
		tmp[i] = correction
	end
	if (tmp[n] * S[n-1]) > 0
		correction = sign(tmp[n]) * min(abs(tmp[n]), abs(3 * S[n-1]))
	else
		correction = zero(T)
	end
	tmp[n] = correction
end




function limit(::HuynRational, s::T, t::T) where {T}
	st = s * t
	if st <= 0
		return zero(T)
	end
	return st * 3 * (s + t) / (s^2 + 4 * st + t^2)
end

function limit(::VanAlbada, s::T, t::T) where {T}
	st = s * t
	if st == 0
		return zero(T)
	end
	return st * (s + t) / (s^2 + t^2)
end

function limit(::VanLeer, s::T, t::T) where {T}
	st = s * t
	if st <= 0
		return zero(T)
	end
	return 2 * st / (s + t) #warning, the product s*t can be zero even when s or t are not 0, this rewrite helps saving accuracy
end

function limit(::FritschButland, s::T, t::T) where {T}
	st = s * t
	if st <= 0
		return zero(T)
	end
	if abs(s) <= abs(t)
		return 3 * st / (2 * s + t)
	end
	return 3 * st / (s + 2 * t)   # (1+dxp / (dxp+dx)) * t + (2 - dxp / (dxp+dx)) * s
end

function fillDerivativeEstimate(limiter::LimiterDerivative, dx::AbstractArray{TX}, S::AbstractArray{T}, b::AbstractArray{T}) where {T, TX}
	n = length(S)
	for i ∈ 2:n
		b[i] = limit(limiter, S[i-1], S[i])
	end
end

function fillDerivativeEstimate(limiter::Fukasawa, dx::AbstractArray{TX}, S::AbstractArray{T}, b::AbstractArray{T}) where {T, TX}
	n = length(S)
	for i ∈ 2:n
		li = sqrt(dx[i]^2 + (S[i] * dx[i])^2)
		lim = sqrt(dx[i-1]^2 + (S[i-1] * dx[i-1])^2)
		denom = (S[i] * dx[i] / li - S[i-1] * dx[i-1] / lim)
		b[i] = denom == zero(T) ? S[i] : -(dx[i] / li - dx[i-1] / lim) / denom
	end
end


function fillDerivativeEstimate(limiter::Bessel, dx::AbstractArray{TX}, S::AbstractArray{T}, b::AbstractArray{T}) where {T, TX}
	n = length(S)
	for i ∈ 2:n
		b[i] = (dx[i-1] * S[i] + dx[i] * S[i-1]) / (dx[i-1] + dx[i])
	end
end

function fillDerivativeEstimate(limiter::Hermite, dx::AbstractArray{TX}, S::AbstractArray{T}, b::AbstractArray{T}) where {T, TX}
	n = length(S)
	for i ∈ 2:n
		b[i] = limiter.b[i]
	end
end

function fillDerivativeEstimate(limiter::Brodlie, dx::AbstractArray{TX}, S::AbstractArray{T}, b::AbstractArray{T}) where {T, TX}
	n = length(S)
	for i ∈ 2:n
		s, t = S[i-1], S[i]
		st = s * t
		if st <= 0
			b[i] = zero(T)
		else
			α = (dx[i-1] + 2 * dx[i]) / (3 * (dx[i-1] + dx[i]))
			b[i] = (st) / (α * t + (1 - α) * s)
		end
	end
end



normpdf(x) = exp(-x^2 / 2) / sqrt(2π)
normcdf(x) = erfc(-x / sqrt(2)) / 2

#Integral from z to Infty. i is index of z in pp representation.
#Assumes linear extrapolation for now.
function evaluateHermiteIntegralBounded(pp::PPInterpolation.PP{2, T, U}, i::Int, z::TZ)::T where {T, U, TZ}
	n = length(pp.x)
	if i > length(pp.x)
		i -= 1
	end
	integral = zero(z)
	l = z
	pdfL = normpdf(l)
	cdfL = normcdf(l)
	if z <= pp.x[1]
		#should be up to x[1]
		r = pp.x[1]
		pdfR = normpdf(r)
		cdfR = normcdf(r)
		slope = pp.b[1]
		moment = (pp.a[1] - pp.x[1] * slope) * (cdfR - cdfL) - slope * (pdfR - pdfL)
		integral += moment
		pdfL = pdfR
		cdfL = cdfR
		i = 0
	elseif z < pp.x[n]
		r = pp.x[i+1]
		pdfR = normpdf(r)
		cdfR = normcdf(r)
		moment = (pp.a[i] - pp.x[i] * (pp.b[i]) + pp.c[i, 1] * (pp.x[i]^2 + 1)) * (cdfR - cdfL)
		moment += pdfL * (pp.b[i] - pp.c[i, 1] * (2 * pp.x[i] - l)) - pdfR * (pp.b[i] - pp.c[i, 1] * (2 * pp.x[i] - r))
		integral += moment
		pdfL = pdfR
		cdfL = cdfR
	end
	for j ∈ i+1:n-1
		l = pp.x[j]
		r = pp.x[j+1]
		pdfR = normpdf(r)
		cdfR = normcdf(r)
		moment = (pp.a[j] - pp.x[j] * (pp.b[j]) + pp.c[j, 1] * (pp.x[j]^2 + 1)) * (cdfR - cdfL)
		moment += pdfL * (pp.b[j] - pp.c[j, 1] * (2 * pp.x[j] - l)) - pdfR * (pp.b[j] - pp.c[j, 1] * (2 * pp.x[j] - r))
		integral += moment
		pdfL = pdfR
		cdfL = cdfR
	end
	l = max(pp.x[n], z)
	slope = PPInterpolation.evaluateDerivativePiece(pp, n - 1, pp.x[n])
	yn = PPInterpolation.evaluatePiece(pp, n - 1, pp.x[n])
	moment = (yn - slope * pp.x[n]) * (1 - cdfL) + slope * pdfL
	integral += moment
	if isnan(integral) || isinf(integral)
		throw(DomainError(integral, "infinite integral"))
	end
	return integral
end

function hermiteIntegralRightExtrapolation(pp::PPInterpolation.PP{N, T, U}, pdfL, cdfL, rightExtrapolation::ZeroExtrapolation) where {N, T, U}
	return zero(cdfL)
end
function hermiteIntegralLeftExtrapolation(pp::PPInterpolation.PP{N, T, U}, pdfL, cdfL, leftExtrapolation::ZeroExtrapolation) where {N, T, U}
	return zero(cdfL)
end

function hermiteIntegralLeftExtrapolation(pp::PPInterpolation.PP{N, T, U}, pdfL, cdfL, leftExtrapolation::LinearAutoExtrapolation) where {N, T, U}
	l = pp.x[1]
	slope = pp.b[1]
	(pp.a[1] - pp.x[1] * slope) * cdfL - slope * pdfL
end

function hermiteIntegralRightExtrapolation(pp::PPInterpolation.PP{N, T, U}, pdfL, cdfL, rightExtrapolation::LinearAutoExtrapolation) where {N, T, U}
	n = length(pp.x)
	l = pp.x[n]
	slope = evaluateDerivativePiece(pp, n - 1, pp.x[n])
	yn = evaluatePiece(pp, n - 1, pp.x[n])
	(yn - slope * pp.x[n]) * (1 - cdfL) + slope * pdfL
end

function hermiteIntegralLeftExtrapolation(pp::PPInterpolation.PP{N, T, U}, pdfL, cdfL, leftExtrapolation::ConstantAutoExtrapolation) where {N, T, U}
	pp.a[1] * cdfL
end

function hermiteIntegralRightExtrapolation(pp::PPInterpolation.PP{N, T, U}, pdfL, cdfL, rightExtrapolation::ConstantAutoExtrapolation) where {N, T, U}
	n = length(pp.x)
	l = pp.x[n]
	yn = evaluatePiece(pp, n - 1, pp.x[n])
	yn * (1 - cdfL)
end

"Integral of pp(x)*exp(-x^2 / 2)/sqrt(2π) (the standard normal density) from -Infty to +Infty."
function evaluateHermiteIntegral(pp::PPInterpolation.PP{3, T, U}; leftExtrapolation = ConstantAutoExtrapolation(), rightExtrapolation = ConstantAutoExtrapolation()) where {T, U}
	n = length(pp.x)
	l = pp.x[1]
	pdfL = normpdf(l)
	cdfL = normcdf(l)
	integral = hermiteIntegralLeftExtrapolation(pp, pdfL, cdfL, leftExtrapolation)
	for i ∈ 1:n-1
		l = pp.x[i]
		r = pp.x[i+1]
		pdfR = normpdf(r)
		cdfR = normcdf(r)
		moment = (pp.a[i] - pp.x[i] * (pp.b[i] + pp.c[i, 2] * (pp.x[i]^2 + 3)) + pp.c[i, 1] * (pp.x[i]^2 + 1)) * (cdfR - cdfL)
		moment += pdfL * (pp.b[i] - pp.c[i, 1] * (2 * pp.x[i] - l) + pp.c[i, 2] * (3 * pp.x[i]^2 - 3 * l * pp.x[i] + l^2 + 2)) - pdfR * (pp.b[i] - pp.c[i, 1] * (2 * pp.x[i] - r) + pp.c[i, 2] * (3 * pp.x[i]^2 - 3 * pp.x[i] * r + r^2 + 2))
		integral += moment
		pdfL = pdfR
		cdfL = cdfR
	end
	integral += hermiteIntegralRightExtrapolation(pp, pdfL, cdfL, rightExtrapolation)
	if isnan(integral) || isinf(integral)
		throw(DomainError(integral, "infinite integral"))
	end
	return integral
end
