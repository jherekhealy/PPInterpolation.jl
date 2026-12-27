export BicubicPP, makeBicubicPP

"""
	BicubicPP

Bicubic interpolation on a rectangular grid of knots `x` and `y`. On each cell, it is the bicubic Hermite polynomial defined by
the values `f[i,j]`, the first derivatives `fx`, `fy` and the cross derivative `fxy` at the four corners.

Built by [`makeBicubicPP`](@ref) and evaluated with `spline(x, y)`, `evaluate(spline, x, y)` or `evaluateDerivative(spline, x, y, nx, ny)`.
"""
struct BicubicPP{T, TX, TY, EX <: PPExtrapolation, EY <: PPExtrapolation}
	f::Matrix{T}
	fx::Matrix{T}
	fy::Matrix{T}
	fxy::Matrix{T}
	x::Vector{TX}
	y::Vector{TY}
	extrapolation::Tuple{EX, EY}
	function BicubicPP(f::Matrix{T}, fx::Matrix{T}, fy::Matrix{T}, fxy::Matrix{T}, x::Vector{TX}, y::Vector{TY}, extrapolation::Tuple{EX, EY}) where {T, TX, TY, EX, EY}
		checkGrid(x, y, f)
		if !(size(f) == size(fx) == size(fy) == size(fxy))
			throw(DimensionMismatch("f, fx, fy and fxy must have the same size, got $(size(f)), $(size(fx)), $(size(fy)) and $(size(fxy))"))
		end
		new{T, TX, TY, EX, EY}(f, fx, fy, fxy, x, y, extrapolation)
	end
end

function checkGrid(x, y, f)
	if size(f) != (length(x), length(y))
		throw(DimensionMismatch("f must have one row per x and one column per y, got $(size(f)) for $(length(x)) x and $(length(y)) y"))
	end
	for knots in (x, y)
		if length(knots) < 2 || !issorted(knots, lt = <=)
			throw(ArgumentError("there must be at least two knots in each direction, in strictly increasing order"))
		end
	end
end

"The same setting in both directions, or a tuple with the one for `x` and the one for `y`."
perDirection(setting) = (setting, setting)
perDirection(settings::Tuple{Any, Any}) = settings

#The cross derivative is obtained by applying the one-dimensional scheme to first derivatives. The boundary values and constraints
#on the interpolated values do not apply to those: the derivative along y of a boundary value constant in x is zero.
crossBoundary(bc::BoundaryCondition) = bc
crossBoundary(::FirstDerivative) = FirstDerivative(0)
crossBoundary(::SecondDerivative) = SecondDerivative(0)
crossKind(kind::DerivativeKind) = kind
crossKind(::C2HymanNonNegative) = C2()

"True if the first derivatives are linear in the interpolated values, in which case the order of differentiation does not matter."
isLinear(::DerivativeKind) = false
isLinear(::Union{C2, Bessel}) = true

"First derivatives at the knots `x` of the cubic splines through each column of `f`."
function columnDerivatives(x::Vector, f::Matrix{T}, kind::DerivativeKind, left::BoundaryCondition, right::BoundaryCondition) where {T}
	n = length(x)
	dx = diff(x)
	d = similar(f)
	if n == 2
		d .= (f[2:2, :] .- f[1:1, :]) ./ dx[1]
		return d
	end
	leftBoundary, leftValue = boundaryPair(left, T)
	rightBoundary, rightValue = boundaryPair(right, T)
	#the same factorization is used for all the columns
	system = derivativeSystem(kind, dx, leftBoundary, rightBoundary)
	S = Vector{T}(undef, n - 1)
	for j in axes(f, 2)
		y = view(f, :, j)
		for i in eachindex(S)
			S[i] = (y[i+1] - y[i]) / dx[i]
		end
		knotDerivatives!(view(d, :, j), system, kind, y, dx, S, leftBoundary, leftValue, rightBoundary, rightValue)
	end
	return d
end

"""
	makeBicubicPP(x, y, f, kind = C2(); left = Natural(), right = Natural(), extrapolation = LinearAutoExtrapolation())

Bicubic spline interpolating `f[i,j]` at `(x[i], y[j])`. The derivatives at the knots are computed by the one-dimensional scheme `kind`
along each direction, with the same options as [`makeCubicPP`](@ref). `left` and `right` are the boundary conditions at the first and last knots.
Each option is either common to both directions, or a tuple with the one for `x` and the one for `y`, for example `left = (NotAKnot(), Natural())`.

With `C2()`, this is the tensor product cubic spline: the same as interpolating along one direction and then along the other.
The schemes preserving monotonicity do so only along the grid lines, not necessarily inside the cells.
`Hermite` is not supported, use the `BicubicPP` constructor if the derivatives are known.
"""
function makeBicubicPP(
	x::AbstractVector,
	y::AbstractVector,
	f::AbstractMatrix,
	kind::Union{DerivativeKind, Tuple{DerivativeKind, DerivativeKind}} = C2();
	left = Natural(),
	right = Natural(),
	extrapolation = LinearAutoExtrapolation(),
)
	checkGrid(x, y, f)
	kindX, kindY = perDirection(kind)
	if kindX isa Hermite || kindY isa Hermite
		throw(ArgumentError("Hermite is not supported in two dimensions, use BicubicPP(f, fx, fy, fxy, x, y, extrapolation)"))
	end
	leftX, leftY = perDirection(left)
	rightX, rightY = perDirection(right)
	#copies, such that the spline does not change along with the input
	V = coefficientType(eltype(f), eltype(x), eltype(y), imposedType.((leftX, leftY, rightX, rightY))...)
	xv, yv, fv = collect(float.(x)), collect(float.(y)), Matrix{V}(f)
	fx = columnDerivatives(xv, fv, kindX, leftX, rightX)
	fy = permutedims(columnDerivatives(yv, permutedims(fv), kindY, leftY, rightY))
	fxy = permutedims(columnDerivatives(yv, permutedims(fx), crossKind(kindY), crossBoundary(leftY), crossBoundary(rightY)))
	if !(isLinear(kindX) && isLinear(kindY))
		#the other order of differentiation gives another result: the average does not favour any direction
		fyx = columnDerivatives(xv, fy, crossKind(kindX), crossBoundary(leftX), crossBoundary(rightX))
		fxy .= (fxy .+ fyx) ./ 2
	end
	return BicubicPP(fv, fx, fy, fxy, xv, yv, perDirection(extrapolation))
end

Base.size(p::BicubicPP) = size(p.f)
Base.broadcastable(p::BicubicPP) = Ref(p)
(spl::BicubicPP)(x, y) = evaluate(spl, x, y)

"Weights of `f[i]`, `f[i+1]`, `f'[i]`, `f'[i+1]` in the derivative of order `n` at `z` of the cubic Hermite polynomial on `[x0, x1]`."
@inline function hermiteWeights(x0, x1, z, n::Int)
	h = x1 - x0
	t = (z - x0) / h
	if n == 0
		w = t^2 * (3 - 2t)
		return (1 - w, w, h * t * (1 - t)^2, h * t^2 * (t - 1))
	elseif n == 1
		w = 6t * (1 - t) / h
		return (-w, w, (1 - t) * (1 - 3t), t * (3t - 2))
	elseif n == 2
		w = (6 - 12t) / h^2
		return (-w, w, (6t - 4) / h, (6t - 2) / h)
	end
	w = -12 / h^3 * one(t)
	return (-w, w, 6 / h^2 * one(t), 6 / h^2 * one(t))
end

#weights of the value and derivative at an end knot, in the derivative of order n of the extrapolation at a distance d of the knot
endWeights(::ZeroExtrapolation, d, n::Int) = (zero(d), zero(d))
endWeights(::ConstantAutoExtrapolation, d, n::Int) = (n == 0 ? one(d) : zero(d), zero(d))
endWeights(::LinearAutoExtrapolation, d, n::Int) = n == 0 ? (one(d), d) : (zero(d), n == 1 ? one(d) : zero(d))

"Index of the piece containing `z` and the corresponding weights, taking into account the extrapolation."
@inline function pieceWeights(x::Vector, z, extrapolation::PPExtrapolation, n::Int)
	m = length(x)
	if !(extrapolation isa PieceAutoExtrapolation)
		if z < x[1]
			w, wd = endWeights(extrapolation, z - x[1], n)
			return 1, (w, zero(w), wd, zero(w))
		elseif z > x[m]
			w, wd = endWeights(extrapolation, z - x[m], n)
			return m - 1, (zero(w), w, zero(w), wd)
		end
	end
	i = clamp(searchsortedlast(x, z), 1, m - 1)
	return i, hermiteWeights(x[i], x[i+1], z, n)
end

"Value of the bicubic spline at `(x, y)`."
evaluate(self::BicubicPP, x, y) = evaluateDerivative(self, x, y, 0, 0)

"""
	evaluateDerivative(spline::BicubicPP, x, y, nx, ny)

Partial derivative of the bicubic spline at `(x, y)`, of order `nx` in `x` and `ny` in `y`, each between 0 and 3.
"""
@inline function evaluateDerivative(self::BicubicPP, x, y, nx::Int, ny::Int)
	if !(0 <= nx <= 3 && 0 <= ny <= 3)
		throw(ArgumentError("the orders of differentiation must be between 0 and 3, got $nx and $ny"))
	end
	i, (u0, u1, du0, du1) = pieceWeights(self.x, x, self.extrapolation[1], nx)
	j, (v0, v1, dv0, dv1) = pieceWeights(self.y, y, self.extrapolation[2], ny)
	#interpolation along x, at the knot k of y, of the values a with derivatives b
	along(a, b, k) = u0 * a[i, k] + u1 * a[i+1, k] + du0 * b[i, k] + du1 * b[i+1, k]
	return v0 * along(self.f, self.fx, j) + v1 * along(self.f, self.fx, j + 1) +
		   dv0 * along(self.fy, self.fxy, j) + dv1 * along(self.fy, self.fxy, j + 1)
end
