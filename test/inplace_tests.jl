using PPInterpolation, Test, Random

#in a function, such that only the allocations of makeCubicPP! are counted
function inPlaceAllocations(pp, x, y, kind)
	makeCubicPP!(pp, x, y, kind, left = NotAKnot(), right = FirstDerivative(0.3))
	return @allocated makeCubicPP!(pp, x, y, kind, left = NotAKnot(), right = FirstDerivative(0.3))
end

@testset "InPlace" begin
	rng = MersenneTwister(1)
	bcs = (Natural(), NotAKnot(), FirstDifference(), FirstDerivative(0.7), SecondDerivative(-0.4))
	same(p, q) = p.a == q.a && p.b == q.b && p.c == q.c && p.x == q.x
	for n in (2, 3, 4, 20)
		x, y = cumsum(rand(rng, n) .+ 0.05), randn(rng, n)
		kinds = (C2(), C2Hyman89(), C2HymanNonNegative(), C2MP(), C2MP2(), Bessel(), Fukasawa(), HuynRational(), VanAlbada(), VanLeer(), FritschButland(), Brodlie(), Hermite(randn(rng, n)))
		for kind in kinds
			#starts from unrelated coefficients
			pp = makeCubicPP(cumsum(rand(rng, n)), randn(rng, n), VanLeer(), extrapolation = ConstantAutoExtrapolation())
			for left in bcs, right in bcs
				@test makeCubicPP!(pp, x, y, kind, left = left, right = right) === pp
				@test same(pp, makeCubicPP(x, y, kind, left = left, right = right))
			end
			@test pp(x[1] - 1) == y[1] #same extrapolation as before
			@test inPlaceAllocations(pp, x, y, kind) == 0
		end
	end
	x, y = cumsum(rand(rng, 6)), randn(rng, 6)
	#views, ranges and other types of numbers
	pp = PP(3, Float64, Float64, 5)
	@test same(makeCubicPP!(pp, view(x, 1:5), view(y, 1:5)), makeCubicPP(x[1:5], y[1:5]))
	@test same(makeCubicPP!(pp, 0:4, 1:5), makeCubicPP(0.0:4.0, 1.0:5.0))
	@test_throws DimensionMismatch makeCubicPP!(pp, x, y)
	@test_throws DimensionMismatch makeCubicPP!(pp, x[1:5], y)
	for kind in (C2(), VanLeer())
		@test_throws DimensionMismatch makeCubicPP(x[1:5], y, kind)
		@test_throws DimensionMismatch makeCubicPP(x, y[1:5], kind)
	end
	@test_throws ArgumentError makeCubicPP!(PP(3, Float32, Float64, 6), x, y)

	#very uneven knots, compared to high precision
	for _ in 1:100, left in bcs, right in bcs
		n = rand(rng, 3:12)
		x, y = cumsum(10.0 .^ (4 .* rand(rng, n) .- 2)), randn(rng, n)
		reference = makeCubicPP(big.(x), big.(y), left = left, right = right).b
		@test maximum(abs.(makeCubicPP(x, y, left = left, right = right).b .- reference)) <= 1e-8 * maximum(abs, reference)
	end
end
