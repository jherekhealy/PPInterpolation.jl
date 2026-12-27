using PPInterpolation, Test
using ForwardDiff

@testset "Akima" begin
	x = [3.0, 5.0, 6.0, 8.0, 9.0, 11.0, 12.0, 14.0, 15.0]
	f = [10.0, 10.0, 10.0, 10.0, 10.5, 15.0, 50.0, 60.0, 85.0]
	varieties = [C2Hyman89(), C2MP(), HuynRational(), VanLeer(), FritschButland(), Brodlie(), VanAlbada()]
	for v in varieties
		spline = makeCubicPP(x, f, PPInterpolation.SECOND_DERIVATIVE, 0.0, PPInterpolation.SECOND_DERIVATIVE, 0.0, v)
		nSample = 1000
		previousVal = spline(x[1])
		for i ∈ 1:nSample
			ti = x[1] + (x[end] - x[1]) * (i) / (nSample)
			zval = spline(ti)
			if i > 2
				@test zval >= previousVal
			end
			previousVal = zval
		end
	end


	# nSample = 10
	# spline = makeCubicPP(x, f, PPInterpolation.FIRST_DERIVATIVE,0.0, PPInterpolation.FIRST_DERIVATIVE,0.0, PPInterpolation.Fukasawa())
	# previousVal = spline(x[1])
	# for i = 1:nSample
	#     ti = x[1] + (x[end] - x[1]) * (i) / (nSample)
	#     zval = spline(ti)
	#     if i > 2
	#         @test zval >= previousVal
	#     end
	#     previousVal = zval
	# end

	#     varieties = [ C2Hyman89(), C2MP(), HuynRational(), VanLeer(), FritschButland(), Brodlie(), VanAlbada() ]^C
	#  p = plot()
	#  for v in varieties
	#        spline = makeCubicPP(x,f,PPInterpolation.SECOND_DERIVATIVE,0.0,PPInterpolation.SECOND_DERIVATIVE,0.0,v)
	#        plot!(p, t, spline.(t), label=string(v))
	#        end
	#  plot!(legend=:top)

end

@testset "FritschCarlson" begin
	x = [7.99, 8.09, 8.19, 8.7, 9.2, 10.0, 12.0, 15.0, 20.0]
	f = [0.0, 2.76429e-5, 4.37498e-2, 0.169183, 0.469428, 0.943740, 0.998636, 0.999919, 0.999994]

	varieties = [C2Hyman89(), C2MP(), HuynRational(), VanLeer(), FritschButland(), Brodlie(), VanAlbada()]
	for v in varieties
		spline = makeCubicPP(x, f, PPInterpolation.SECOND_DERIVATIVE, 0.0, PPInterpolation.SECOND_DERIVATIVE, 0.0, v)
		nSample = 1000
		previousVal = spline(x[1])
		for i ∈ 1:nSample
			ti = x[1] + (x[end] - x[1]) * (i) / (nSample)
			zval = spline(ti)
			if i > 2
				@test zval >= previousVal
			end
			previousVal = zval
		end
	end
end
@testset "LimiterBoundaries" begin
	x = [0.0, 1.0, 2.5, 3.0, 4.5]
	y = 2 .* x .+ 1
	for v in [Bessel(), VanLeer(), VanAlbada(), FritschButland(), Brodlie(), HuynRational()]
		spline = makeCubicPP(x, y, PPInterpolation.NOT_A_KNOT, 0.0, PPInterpolation.NOT_A_KNOT, 0.0, v)
		@test isapprox(spline.b[1], 2.0, atol = 1e-14)
		@test isapprox(spline.b[end], 2.0, atol = 1e-14)
	end
end

@testset "LimiterFlatAndExtrema" begin
	#increasing then flat, and a local maximum: the spline must stay flat and not overshoot
	x = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
	y = [0.0, 1.0, 2.0, 2.0, 1.0, 1.0]
	for v in [VanAlbada(), Brodlie()]
		spline = makeCubicPP(x, y, PPInterpolation.FIRST_DIFFERENCE, 0.0, PPInterpolation.FIRST_DIFFERENCE, 0.0, v)
		z = range(2.0, 3.0, length = 101)
		@test maximum(abs.(spline.(z) .- 2.0)) < 1e-14
		z = range(4.0, 5.0, length = 101)
		@test maximum(abs.(spline.(z) .- 1.0)) < 1e-14
	end
end

@testset "C2MP2Symmetry" begin
	x = [0.0, 1.0, 2.0, 3.0, 4.0]
	y = [0.0, 1.0, 3.0, 3.5, 6.0]
	b = makeCubicPP(x, y, PPInterpolation.FIRST_DIFFERENCE, 0.0, PPInterpolation.FIRST_DIFFERENCE, 0.0, C2MP2()).b
	bm = makeCubicPP(x, -y, PPInterpolation.FIRST_DIFFERENCE, 0.0, PPInterpolation.FIRST_DIFFERENCE, 0.0, C2MP2()).b
	@test b ≈ -bm
end

@testset "HaganCurveAuto" begin
	#for quintic: first pass compute cubic first derivative, second pass, use cubic b, and optimize second derivative.
	t = [0.0, 0.1, 1.0, 2.0, 3.0, 4.0, 9.0, 20.0, 30.0]
	y = [0.06, 0.06, 0.06, 0.05, 0.05, 0.05, 0.065, 0.06, 0.06]
	t = [0.0, 0.1, 1.0, 4.0, 9.0, 20.0, 30.0]
	y = [0.081, 0.081, 0.07, 0.044, 0.07, 0.04, 0.03]
	t = [0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5]
	y = [0.012, 0.008, 0.0104, 0.00995, 0.010633333333333333, 0.010849999999999999, 0.010179999999999998, 0.009816666666666665, 0.008612499999999999, 0.007789999999999998, 0.007741666666666665, 0.007635714285714285]

	# t = [0.0, 0.1, 1, 2, 3, 4, 5, 6, 7, 30.0]
	# f = [0.01, 0.01, 0.01, 0.01, 0.01, 0.03, 0.03, 0.03, 0.03, 0.02]
	# y = zeros(length(t))
	# y[1] = f[1]
	# y[2:end] = (y[1:end-1] .* t[1:end-1] + (t[2:end]-t[1:end-1]) .* f[2:end]) ./ t[2:end]
	# y[3:end-2] = f[3:end-2] ./ t[3:end-2]
	# println(y)
	yt = zeros(length(t))
	yt[1:end] = y[1:end] .* t[1:end]
	spline = makeCubicPP(t, yt, PPInterpolation.SECOND_DERIVATIVE, 0.0, PPInterpolation.SECOND_DERIVATIVE, 0.0, C2())
	nSample = 1000
	for i ∈ 1:nSample
		ti = (t[end]) * (i) / (nSample)
		val = evaluateDerivative(spline, ti)
		autoval = ForwardDiff.derivative(spline, ti)
		@test isapprox(val, autoval, atol = 1e-15)
	end
	#AUTODIFF // where is autodiff useful (hagan wave read),  BigFloat
end

using Random
struct ReflectingAngle <: PPInterpolation.LimiterDerivative end

function PPInterpolation.fillDerivativeEstimate(limiter::ReflectingAngle, dx::AbstractArray{TX}, S::AbstractArray{T}, b::AbstractArray{T}) where {T, TX}
	# @. b[2:end-1] = (dx[1:end-1] * S[2:end] + dx[2:end] * S[1:end-1]) / (dx[1:end-1] + dx[2:end])
	n = length(S)
	for i ∈ 2:n
		tan2a = (S[i] + S[i-1]) / (1 - S[i] * S[i-1])
		sqrtDisc = sqrt(1 + tan2a^2)
		tana = (-1 - sqrtDisc) / (tan2a)
		tanb = (-1 + sqrtDisc) / (tan2a)
		b[i] = if tan2a == zero(T)
			zero(T)
		elseif sign(tana) == sign(S[i-1])
			tana
		else
			tanb
		end
	end
end

@testset "FiveHundredAngle" begin
	#  Random.seed!(1)
	#  x = sort(rand(500));
	#  y = rand(500);
	x = [3.0, 5.0, 6.0, 8.0, 9.0, 11.0, 12.0, 14.0, 15.0]
	y = [10.0, 10.0, 10.0, 10.0, 10.5, 15.0, 50.0, 60.0, 85.0]
	spline = makeCubicPP(x, y, PPInterpolation.FIRST_DERIVATIVE, 0.0, PPInterpolation.FIRST_DERIVATIVE, 0.0, Fukasawa())
	z = collect(range(x[1], stop = x[end], length = 500))
	yNew = Array{Float64}(undef, length(z))
	yNew[1:end] = spline(z)
	@test isapprox(y[5], spline(x[5]), atol = 1e-15)
	splineb = makeCubicPP(x, y, PPInterpolation.FIRST_DERIVATIVE, 0.0, PPInterpolation.FIRST_DERIVATIVE, 0.0, ReflectingAngle())
	ybNew = Array{Float64}(undef, length(z))
	ybNew[1:end] = splineb(z)
	for i ∈ 1:length(yNew)
		@test isapprox(yNew[i], ybNew[i], atol = 1e-8)
	end
end
using QuadGK
@testset "FiveHundred" begin
	Random.seed!(1)
	x = sort(rand(500))
	y = rand(500)
	spline = makeCubicPP(x, y, PPInterpolation.SECOND_DERIVATIVE, 0.0, PPInterpolation.SECOND_DERIVATIVE, 0.0, C2())
	z = collect(range(x[1], stop = x[end], length = 500))
	yNew = Array{Float64}(undef, length(x))
	yNew[1:end] = spline(z)
	@test isapprox(y[10], spline(x[10]), atol = 1e-15)
	yNewCopy = Array{Float64}(undef, length(x))
	for i ∈ 1:length(z)
		yNew[i] = spline(z[i])
	end
	evaluateSorted!(spline, yNewCopy, z)
	for i ∈ 1:length(yNew)
		@test isapprox(yNew[i], yNewCopy[i], atol = 0.0)
	end
	q = QuadraticLagrangePP(x, y)
	evaluateSorted!(q, yNew, z)
	@test isapprox(y[10], q(x[10]), atol = 1e-15)
	@test evaluateSorted(q, z) ≈ q.(z)
	val = evaluateDerivative(q, 0.5)
	autoval = ForwardDiff.derivative(q, 0.5)
	@test isapprox(val, autoval, atol = 1e-12)
	# integration tests
	lower_bounds = rand(100) * (x[end] - x[1]) .+ x[1]
	upper_bounds = rand(100) * (x[end] - x[1]) .+ x[1]
	for (lower, upper) in zip(lower_bounds, upper_bounds)
		val = evaluateIntegral(spline, lower, upper)
		quadval = quadgk(spline, lower, upper)
		@test isapprox(val, quadval[1], atol = 5e-8)
	end

end

@testset "Quintic" begin
	Random.seed!(1)
	x = sort(rand(500))
	y = rand(500)
	yp = rand(500)
	spline = makeHermiteQuinticPP(x, y, yp)
	z = collect(range(x[1], stop = x[end], length = 500))
	yNew = Array{Float64}(undef, length(x))
	yNew[1:end] = spline(z)
	@test isapprox(y[10], spline(x[10]), atol = 1e-15)
	@test isapprox(yp[10], evaluateDerivative(spline, x[10]), atol = 1e-15)
	zi = (x[10] + x[11]) / 2
	@test isapprox(evaluateSecondDerivative(spline, zi), ForwardDiff.derivative(u -> evaluateDerivative(spline, u), zi), rtol = 1e-8)
	@test isapprox(PPInterpolation.evaluateThirdDerivative(spline, zi), ForwardDiff.derivative(u -> evaluateSecondDerivative(spline, u), zi), rtol = 1e-8)
	@test isapprox(evaluateSecondDerivative(spline, x[1]), evaluateSecondDerivative(spline, nextfloat(x[1])), rtol = 1e-6)
end

@testset "SchumakerExample" begin
	t = Float64.([1, 2, 3, 4, 5])
	z = Float64.([1, 2, 3, 2, 1])
	ref =
		[1 1.08 1.16 1.24 1.32 1.4 1.48 1.56 1.6400000000000001 1.72 1.8 1.88 1.96 2.0408 2.1272 2.22 2.3192000000000004 2.4248000000000003 2.5368 2.6544 2.7600000000000002 2.8463999999999996 2.9135999999999997 2.9616 2.9904 3 2.9904 2.9616 2.9135999999999997 2.8464 2.7600000000000002 2.6544 2.5368 2.4248 2.3192 2.22 2.1272 2.0408 1.96 1.88 1.7999999999999998 1.7200000000000006 1.6400000000000006 1.5600000000000005 1.4800000000000004 1.4000000000000004 1.3200000000000003 1.2400000000000002 1.1600000000000001 1.08 1]

	interp = SchumakerQuadraticPP(t, z, SchumakerDerivative())
	for i ∈ 0:50
		ui = 1.0 + 4i / 50.0
		zi = interp(ui)
		@test isapprox(ref[i+1], zi, atol = 1e-15)
	end
end

@testset "SchumakerRouah" begin
	strike = Float64.([300, 310, 320, 330, 340, 350, 360, 370, 380, 390, 400])
	put = [0.09, 0.136, 0.192, 0.288, 0.404, 0.53, 0.736, 1.232, 1.898, 3.104, 4.93]
	interp = SchumakerQuadraticPP(strike, put, SchumakerDerivative())
	interp2 = SchumakerQuadraticPP(strike, put, LamDerivative{Float64}())
	u = range(strike[1], strike[end], length = 51)
	z = Array{Float64}(undef, length(u))
	for (i, ui) ∈ enumerate(u)
		zi = interp(ui)
		z[i] = zi
		z2i = evaluateSecondDerivative(interp, ui)
		@test z2i >= 0
		z2i2 = evaluateSecondDerivative(interp2, ui)
		@test z2i2 >= 0
	end
	#continuity test
	z0 = evaluate(interp, 399.99)
	z1 = evaluate(interp, 400.01)
	@test isapprox(z0, z1, atol = 1e-2)
	z0 = evaluateDerivative(interp, 399.99)
	z1 = evaluateDerivative(interp, 400.01)
	@test isapprox(z0, z1, atol = 2e-2)
	z0 = evaluateDerivative(interp, 399.99, extrapolation = PieceAutoExtrapolation())
	z1 = evaluateDerivative(interp, 400.01, extrapolation = PieceAutoExtrapolation())
	@test isapprox(z0, z1, atol = 1e-2)

	#Reference from SchumakerSpline.jl package
	refCoeffMatrixSchumaker = [
		1.8750047811244443e-5 0.0043499993625167425 0.09;
		7.50001912449779e-5 0.0046000000000000025 0.11983333120838924;
		3.1249809385346565e-5 0.005100001274966519 0.136;
		0.0005000146992544015 0.005599999999999996 0.17880015702950583;
		0.0002999902808427446 0.007600030398122617 0.192;
		7.500143987302354e-5 0.0096 0.22066721036009534;
		0.00014999674541680286 0.010600010598798521 0.288;
		3.750043494408776e-5 0.011600000000000003 0.32500042831541365;
		2.8124603542096865e-5 0.012100003024556423 0.404;
		0.0018002353811719305 0.012600000000000005 0.5137786746330505;
		0.00025512379154256744 0.0166002655225854 0.53;
		0.00335634009823203 0.02060000000000003 0.6758029293152359;
		0.00195953171768991 0.03510736914867771 0.736;
		0.0006747191898638394 0.04960000000000006 0.8926232151763449;
		0.0005581216788283097 0.05810418330257513 1.232;
		0.00566523476667041 0.06659999999999996 1.7065667131963616;
		0.0025112017886482875 0.09366759336927494 1.898;
		0.003357625115888136 0.12060000000000015 2.4725000241014516;
		0.00462865741705083 0.15174228388632785 3.104;
		0.0011571643542627069 0.18259999999999987 3.6612371398105434
	]
	@test isapprox(refCoeffMatrixSchumaker[:, 1], interp.c[:, 1], atol = 1e-15)
	@test isapprox(refCoeffMatrixSchumaker[:, 2], interp.b[1:end-1], atol = 1e-15)
	@test isapprox(refCoeffMatrixSchumaker[:, 3], interp.a[1:end-1], atol = 1e-15)
	z1 = Array{Float64}(undef, length(u)) #the output
	evaluateSorted!(interp, z1, u)
	@test isapprox(z, z1, atol = 0e-15)
end

include("conversion_tests.jl")
include("design_tests.jl")
include("bicubic_tests.jl")
include("inplace_tests.jl")
