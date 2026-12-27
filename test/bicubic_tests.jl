using PPInterpolation, Test, ForwardDiff, Random

#Independent C2 cubic spline: solves directly for the monomial coefficients of all the pieces, from the definition of the spline.
function referenceSpline(x, y, left, right)
	x, y = big.(x), big.(y)
	m = length(x) - 1
	rows, rhs = Vector{BigFloat}[], BigFloat[]
	#derivative of order d at z of the piece i, as a linear combination of the unknowns
	function piece(i, z, d)
		v = zeros(BigFloat, 4m)
		for k in d:3
			v[4(i-1)+k+1] = factorial(k) ÷ factorial(k - d) * (z - x[i])^(k - d)
		end
		return v
	end
	add(row, value) = (push!(rows, row); push!(rhs, value))
	for i in 1:m
		add(piece(i, x[i], 0), y[i])
		add(piece(i, x[i+1], 0), y[i+1])
	end
	jump(i, d) = piece(i, x[i+1], d) - piece(i + 1, x[i+1], d)
	for i in 1:m-1, d in 1:2
		add(jump(i, d), 0)
	end
	for (bc, i, z, inner) in ((left, 1, x[1], 1), (right, m, x[end], m - 1))
		bc isa NotAKnot && add(jump(inner, 3), 0)
		bc isa FirstDifference && add(piece(i, z, 1), (y[i+1] - y[i]) / (x[i+1] - x[i]))
		bc isa FirstDerivative && add(piece(i, z, 1), bc.value)
		bc isa SecondDerivative && add(piece(i, z, 2), bc.value)
	end
	coefficients = permutedims(reduce(hcat, rows)) \ rhs
	return (z, d) -> sum(piece(clamp(searchsortedlast(x, z), 1, m), z, d) .* coefficients)
end

@testset "NotAKnotThreeKnots" begin
	#the only spline satisfying both conditions without being arbitrary is the parabola
	q(t) = 1 + 2t - 3t^2
	rng = MersenneTwister(5)
	for _ in 1:200
		x = cumsum(rand(rng, 3) .+ 0.05)
		spl = makeCubicPP(x, q.(x), C2(), left = NotAKnot(), right = NotAKnot(), extrapolation = PieceAutoExtrapolation())
		z = range(x[1] - 0.2, x[3] + 0.2, length = 9)
		@test spl.(z) ≈ q.(z) rtol = 1e-10
		@test evaluateDerivative.(spl, z) ≈ 2 .- 6 .* z rtol = 1e-10
	end
	x, y = [0.0, 1.0, 2.5], [-1.0, 0.2, 0.6]
	p(x, y) = q(x) * (2 - y + y^2)
	spl = makeBicubicPP(x, y, p.(x, y'), C2(), left = NotAKnot(), right = NotAKnot())
	@test spl(0.4, 0.3) ≈ p(0.4, 0.3)
	@test evaluateDerivative(spl, 0.4, 0.3, 1, 1) ≈ (2 - 6 * 0.4) * (2 * 0.3 - 1)
end

@testset "MixedTypes" begin
	x = [0.0, 1.0, 2.5, 3.0, 4.2]
	y = [1.0, 2.0, 0.5, 3.0, 1.0]
	F = y .* y'
	#integer knots or values, single precision values
	for kind in (C2(), C2Hyman89(), VanLeer(), Hermite(y)), bc in (Natural(), NotAKnot(), FirstDifference())
		@test makeCubicPP(0:4, y, kind, left = bc)(1.3) ≈ makeCubicPP(collect(0.0:4.0), y, kind, left = bc)(1.3)
		@test makeCubicPP(x, [1, 2, 0, 3, 1], kind, left = bc)(1.3) ≈ makeCubicPP(x, [1.0, 2, 0, 3, 1], kind, left = bc)(1.3)
		@test makeCubicPP(x, Float32.(y), kind, left = bc)(1.3) ≈ makeCubicPP(x, y, kind, left = bc)(1.3)
	end
	@test makeCubicPP([0 // 1, 1 // 1, 3 // 1, 4 // 1], [1 // 1, 2 // 1, 0 // 1, 3 // 1])(3 // 2) === 3 // 2
	@test eltype(makeCubicPP(Float32.(x), Float32.(y)).a) == Float32
	#automatic differentiation with respect to the knots, the derivatives or the boundary values only
	functions = [
		"C2 knots" => t -> makeCubicPP(x .* t, y)(1.2),
		"C2Hyman89 knots" => t -> makeCubicPP(x .* t, y, C2Hyman89())(1.2),
		"VanLeer knots" => t -> makeCubicPP(x .* t, y, VanLeer(), right = NotAKnot())(1.2),
		"Hermite knots" => t -> makeCubicPP(x .* t, y, Hermite(y))(1.2),
		"Hermite derivatives" => t -> makeCubicPP(x, y, Hermite(y .* t))(1.2),
		"boundary value" => t -> makeCubicPP(x, y, left = FirstDerivative(t))(0.6),
		"Linear knots" => t -> makeLinearPP(x .* t, y)(1.2),
		"Quintic knots" => t -> makeHermiteQuinticPP(x .* t, y, y)(1.2),
		"Quintic second derivative" => t -> makeHermiteQuinticPP(x, y, y, t, 0.0)(0.6),
		"Bicubic x" => t -> makeBicubicPP(x .* t, x, F)(1.2, 0.7),
		"Bicubic y" => t -> makeBicubicPP(x, x .* t, F, VanLeer())(1.2, 0.7),
		"Bicubic boundary value" => t -> makeBicubicPP(x, x, F, left = (NotAKnot(), FirstDerivative(t)))(1.2, 0.7),
	]
	h = 1e-5
	@testset "$name" for (name, g) in functions
		@test ForwardDiff.derivative(g, 1.0) ≈ (g(1 + h) - g(1 - h)) / 2h atol = 1e-8
	end
end

@testset "Bicubic" begin
	x = [0.0, 0.7, 1.5, 2.0, 3.2, 4.0]
	y = [-1.0, -0.2, 0.3, 1.1, 2.0]
	f = [sin(xi + yj^2) + xi * yj for xi in x, yj in y]
	xs = [-0.5; x; 0.3; 1.7; 3.9; 4.6]
	ys = [-1.4; y; -0.5; 0.8; 1.9; 2.3]
	extrapolations = (LinearAutoExtrapolation(), ConstantAutoExtrapolation(), PieceAutoExtrapolation(), ZeroExtrapolation())

	@testset "exact for bicubic polynomials" begin
		p(x, y) = (1 + x - 2x^2 + x^3 / 3) * (2 - y + y^2 / 2 - y^3) + x^3 - y
		spl = makeBicubicPP(x, y, p.(x, y'), C2(), left = NotAKnot(), right = NotAKnot(), extrapolation = PieceAutoExtrapolation())
		@test spl.(xs, ys') ≈ p.(xs, ys') rtol = 1e-12
	end

	@testset "tensor product, whichever the first direction" begin
		bcs = (Natural(), NotAKnot(), FirstDifference(), FirstDerivative(0.7), SecondDerivative(-0.4))
		#every pair of boundary conditions, then every extrapolation: they are independent of each other
		cases = [[(kind, bcx, bcy, PieceAutoExtrapolation()) for kind in (C2(), Bessel()) for bcx in bcs for bcy in bcs];
			[(C2(), Natural(), NotAKnot(), ext) for ext in extrapolations]]
		for (kind, bcx, bcy, ext) in cases
			spl = makeBicubicPP(x, y, f, kind, left = (bcx, bcy), right = (bcx, bcy), extrapolation = ext)
			inX(g) = makeCubicPP(x, g, kind, left = bcx, right = bcx, extrapolation = ext)
			inY(g) = makeCubicPP(y, g, kind, left = bcy, right = bcy, extrapolation = ext)
			for u in xs, v in ys
				#a zero extrapolation of the values is not a valid input for a second spline with inhomogeneous conditions
				ext isa ZeroExtrapolation && !(x[1] <= u <= x[end] && y[1] <= v <= y[end]) && (@test spl(u, v) == 0; continue)
				@test spl(u, v) ≈ inY([inX(f[:, j])(u) for j in eachindex(y)])(v) atol = 1e-11
				#extrapolating a constant boundary value first in y would also need it to be zero
				bcx isa Union{FirstDerivative, SecondDerivative} && bcx.value != 0 && continue
				@test spl(u, v) ≈ inX([inY(f[i, :])(v) for i in eachindex(x)])(u) atol = 1e-11
			end
		end
	end

	@testset "independent reference" begin
		rng = MersenneTwister(11)
		bcs = (Natural(), NotAKnot(), FirstDifference(), FirstDerivative(0.7), SecondDerivative(-0.4))
		#a boundary value constant in x does not contribute to the derivatives in x
		differentiated(bc, d) = d > 0 && bc isa Union{FirstDerivative, SecondDerivative} ? typeof(bc)(0) : bc
		for _ in 1:15
			xr, yr = cumsum(rand(rng, rand(rng, 4:6)) .+ 0.1), cumsum(rand(rng, rand(rng, 4:6)) .+ 0.1)
			fr = randn(rng, length(xr), length(yr))
			left, right = (rand(rng, bcs), rand(rng, bcs)), (rand(rng, bcs), rand(rng, bcs))
			spl = makeBicubicPP(xr, yr, fr, left = left, right = right)
			columns = [referenceSpline(xr, c, left[1], right[1]) for c in eachcol(fr)]
			u, v = xr[1] + rand(rng) * (xr[end] - xr[1]), yr[1] + rand(rng) * (yr[end] - yr[1])
			for nx in 0:2
				ref = referenceSpline(yr, [c(u, nx) for c in columns], differentiated(left[2], nx), differentiated(right[2], nx))
				for ny in 0:2
					r = Float64(ref(v, ny))
					@test evaluateDerivative(spl, u, v, nx, ny) ≈ r atol = 1e-11 * (1 + abs(r))
				end
			end
		end
	end

	@testset "derivatives" begin
		for kind in (C2(), VanLeer()), ext in extrapolations
			spl = makeBicubicPP(x, y, f, kind, extrapolation = ext)
			for u in setdiff(xs, x), v in setdiff(ys, y), nx in 0:3, ny in 0:3
				nx < 3 && @test evaluateDerivative(spl, u, v, nx + 1, ny) ≈ ForwardDiff.derivative(t -> evaluateDerivative(spl, t, v, nx, ny), u) atol = 1e-9
				ny < 3 && @test evaluateDerivative(spl, u, v, nx, ny + 1) ≈ ForwardDiff.derivative(t -> evaluateDerivative(spl, u, t, nx, ny), v) atol = 1e-9
			end
		end
		@test_throws ArgumentError evaluateDerivative(makeBicubicPP(x, y, f), 1.0, 0.0, 4, 0)
	end

	@testset "all schemes" begin
		up = [atan(5 * (xi - 1.6)) + tanh(4 * yj) for xi in x, yj in y]
		for kind in (C2Hyman89(), C2HymanNonNegative(), C2MP(), C2MP2(), Bessel(), Fukasawa(), HuynRational(), VanAlbada(), VanLeer(), FritschButland(), Brodlie())
			spl = makeBicubicPP(x, y, up, kind)
			@test spl.(x, y') ≈ up
			@test makeBicubicPP(y, x, up', kind)(0.4, 1.8) ≈ spl(1.8, 0.4)
			#along the grid lines, this is the one-dimensional spline
			@test spl.(xs, y[2]) ≈ makeCubicPP(x, up[:, 2], kind)(xs)
			@test spl.(x[3], ys) ≈ makeCubicPP(y, up[3, :], kind)(ys)
		end
		mixed = makeBicubicPP(x, y, up, (VanLeer(), C2()), extrapolation = (ConstantAutoExtrapolation(), LinearAutoExtrapolation()))
		@test mixed(5.0, 0.4) == mixed(4.0, 0.4)
		@test mixed.(x[3], ys) ≈ makeCubicPP(y, up[3, :], C2())(ys)
	end

	@testset "input" begin
		g = copy(f)
		spl = makeBicubicPP(x, y, g)
		before = spl(1.0, 0.5)
		fill!(g, 0.0)
		@test spl(1.0, 0.5) == before
		@test makeBicubicPP(0:3, 1:2, [i + 2j for i in 0:3, j in 1:2])(1.5, 1.25) ≈ 4.0
		@test @inferred(spl(1.0, 0.5)) isa Float64
		@test_throws DimensionMismatch makeBicubicPP(x, y, f')
		@test_throws ArgumentError makeBicubicPP([0.0, 1.0, 1.0], y, f[1:3, :])
		@test_throws ArgumentError makeBicubicPP(x[1:1], y, f[1:1, :])
		@test_throws ArgumentError makeBicubicPP(x, y, f, Hermite(ones(6)))
	end
end
