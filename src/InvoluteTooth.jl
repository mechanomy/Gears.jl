module InvoluteTooth # this submodule provides functions for drawing gear involutes
  using TestItems
  using DocStringExtensions
  using GLMakie

  using Roots
  using LaTeXStrings
  using Printf
  using UnitTypes
  using ..Gears

  # conventions:
  # An involute begins at a point on the base circle at circular angle alpha.
  # It is parameterized by angle theta (>alpha) above the base radius.
  # Angle theta is geometrically interpreted as the point on the base circle whose tangent line is also perpendicular to the involute, as shown in plotInvoluteConstruction.

  """
    $TYPEDSIGNATURES

    Calculates the x coordinate of a point along the involute.
    Note that the handedness of the involute is determined by th-al: if th-al>0 a right hand involute, th-al<0 is a left hand
  """
  ix(bd::BaseDiameter, al::AbstractAngle, th::AbstractAngle) = (bd.measure/2*( cos(th) + convert(Radian,th-al).value*sin(th) ) )# returns an AbstractLength...

  """
    $TYPEDSIGNATURES

    Calculates the y coordinate of a point along the involute.
    Note that the handedness of the involute is determined by th-al: if th-al>0 a right hand involute, th-al<0 is a left hand
  """
  iy(bd::BaseDiameter, al::AbstractAngle, th::AbstractAngle) = (bd.measure/2*( sin(th) - convert(Radian,th-al).value*cos(th) ))
  @testitem "involute calcs" begin
    using UnitTypes
    @test Gears.InvoluteTooth.ix(BaseDiameter(Meter(2)), Radian(1), Radian(2)) ≈ Meter( 1*(cos(2) + (2-1)*sin(2)) ) #check type correctness
    @test Gears.InvoluteTooth.iy(BaseDiameter(Meter(2)), Radian(1), Radian(2)) ≈ Meter( 1*(sin(2) - (2-1)*cos(2)) )
  end

  """
    $TYPEDSIGNATURES

    Gamma is the angle of the line of symmetry of `iTooth` for a complete gear with `nTeeth`
  """
  gamma(nTeeth::Int, iTooth::Int) = Radian(2*π/nTeeth*iTooth) #gamma is the angle of the line of the tooth center

  """
    $TYPEDSIGNATURES

    Calculates the angular tooth width at the pitch diameter = pi/(2*Nteeth).
  """
  toothAngularWidthAtPitchDiameter(g::AbstractGear) = Radian(π/2/g.nTeeth) #See Dooner#61.

  """
    $TYPEDSIGNATURES

    Finds the angle when the involute has risen `rDesired` above the base diameter
    `bd` is the base diameter
    `gm` is the angle of the tooth's line of symmetry
    `al` is the angle of the involute's root on the base circle
    `rDesired` is the desired radial height of the tooth beyond the base circle
  """
  function findInvoluteAngleAtRadius(;bd::BaseDiameter, gm::AbstractAngle, al::AbstractAngle, rDesired::AbstractLength)
    if rDesired > bd.measure/2
      ix2(th) = toBaseFloat(ix(bd,al,th))*toBaseFloat(ix(bd,al,th))
      iy2(th) = toBaseFloat(iy(bd,al,th))*toBaseFloat(iy(bd,al,th))
      fal(th) = toBaseFloat(rDesired)^2 - ix2(Radian(th)) -iy2(Radian(th))
      thDesired = Radian(find_zero(fal, convert(Radian,gm).value + convert(Radian,gm-al).value*2))
    else 
      @warn "In this domain, where rDesired $rDesired < base radius $(bd.measure/2), a profile shift or undercut is likely desired, not implemented"
      thDesired = al
    end
    return thDesired
  end

  """
    $TYPEDSIGNATURES

    Finds the angle when the involute has risen `rDesired` above the gear's base diameter.
    `g` is the gear
    `rDesired` is the desired radial height of the tooth beyond the base circle
  """
  function findInvoluteAngleAtRadius(g::AbstractGear, rDesired::AbstractLength)
    gm = gamma(g.nTeeth, 0)
    al = gm-toothAngularWidthAtPitchDiameter(g)
    return findInvoluteAngleAtRadius(bd=g.base, gm=gm, al=al, rDesired=rDesired )
  end
  @testitem "findInvoluteAngleAtRadius" begin
    using UnitTypes

    g = GearANSI( PitchDiameter(Inch(2.9167)), 70, Degree(20) ) #sdpsi_S1268Z-024A070
    gm = Gears.InvoluteTooth.gamma(g.nTeeth, 0)
    al = gm-Gears.InvoluteTooth.toothAngularWidthAtPitchDiameter(g)
    @test isapprox( Gears.InvoluteTooth.findInvoluteAngleAtRadius(bd=g.base, gm=gm, al=al, rDesired=g.outside.measure/2), Radian(0.422656), atol=1e-3)
    @test isapprox( Gears.InvoluteTooth.findInvoluteAngleAtRadius(g, g.outside.measure/2), Radian(0.422656), atol=1e-3)

    # certain rDesired are smaller than the base diameter, due to root < base, for which I need to find a better reference
    a = Gears.InvoluteTooth.findInvoluteAngleAtRadius(bd=BaseDiameter(Inch(1.1746)), gm=Radian(0.20944), al=Radian(0.1422), rDesired=Inch(0.5729))
    @test isapprox(a, Radian(0.1422), atol=1e-3)

    # using UnitTypes
    # using GLMakie
    # g = GearANSI( PitchDiameter(Inch(2.9167)), 70, Degree(20) ) #sdpsi_S1268Z-024A070
    # g = GearANSI( PitchDiameter(Inch(1.7500)), 42, Degree(20) ) #sdpsi_10A9Z-024H030
    # g = GearANSI( PitchDiameter(Inch(1.5000)), 36, Degree(20) ) #sdpsi_10A9Z-024H030 # root < base begins here 
    # g = GearANSI( PitchDiameter(Inch(1.2500)), 30, Degree(20) ) #sdpsi_10A9Z-024H030
    # g = GearANSI( PitchDiameter(Inch(1.0000)), 24, Degree(20) ) #sdpsi_10A9Z-024H024
    # g = GearANSI( PitchDiameter(Inch(0.8750)), 21, Degree(20) ) #sdpsi_10A9Z-024H021
    # g = GearANSI( PitchDiameter(Inch(0.8333)), 20, Degree(20) ) #sdpsi_10A9Z-024H020
    # g = GearANSI( PitchDiameter(Inch(0.7500)), 18, Degree(20) ) #sdpsi_10A9Z-024H018
    # println("$(g.nTeeth):\n$(g.base)\n$(g.root)\n$(g.pitch)\n$(g.outside)")
    # fig = Gears.InvoluteTooth.plotInvoluteConstruction(g)
    # fig = Gears.InvoluteTooth.plotGearTeeth(g, fig)
    # display(fig)
  end

  """
    $TYPEDSIGNATURES

    Returns (x,y) positions tracing the gear teeth for gear `g`. 
    (x,y) is a vector of Measures which <:AbstractLength.
  """
  function getToothProfilePoints(g::G where G<:Gears.AbstractGear; nPerTooth::Int=100)
    nPerInvolute = convert(Int64,round(nPerTooth/2)) #this may be better defined by physical spacing...

    xs = Meter.(zeros(g.nTeeth*nPerInvolute*2+1))
    ys = Meter.(zeros(g.nTeeth*nPerInvolute*2+1))
    for i in 1:round(g.nTeeth)
      gm=gamma(g.nTeeth, i) 

      psi = Radian(acos(g.base.measure.value/g.pitch.measure.value))
      vpsi = Radian(tan(psi))-psi

      # tooth frontside
      alPitch = gm - toothAngularWidthAtPitchDiameter(g) #cf fig2.4 2012Dooner
      alBase = alPitch - vpsi 
      thOutside = findInvoluteAngleAtRadius(bd=g.base, gm=gm, al=alBase, rDesired=g.outside.measure/2) # this is the angle of the involute tip at the outside diameter
      # println("about to findInvolute($(g.base), $gm, $alBase, $(g.root.measure/2))")
      thRoot = findInvoluteAngleAtRadius(bd=g.base, gm=gm, al=alBase, rDesired=g.root.measure/2)
      ths = Radian.(LinRange(convert(Radian,thRoot).value, convert(Radian,thOutside).value, nPerInvolute))
      for j = 1:nPerInvolute
        xs[(i-1)*2*nPerInvolute + j] = Gears.InvoluteTooth.ix(g.base, alBase, ths[j])
        ys[(i-1)*2*nPerInvolute + j] = Gears.InvoluteTooth.iy(g.base, alBase, ths[j])
      end

      # tooth backside
      btPitch = gm + toothAngularWidthAtPitchDiameter(g) #cf fig2.4 2012Dooner
      btBase = btPitch + vpsi 
      thOutside = findInvoluteAngleAtRadius(bd=g.base, gm=gm, al=btBase, rDesired=g.outside.measure/2) # this is the angle of the involute tip at the outside diameter
      thRoot = findInvoluteAngleAtRadius(bd=g.base, gm=gm, al=btBase, rDesired=g.root.measure/2)
      ths = Radian.(LinRange(convert(Radian,thOutside).value, convert(Radian,thRoot).value, nPerInvolute))
      for j = 1:nPerInvolute
        xs[(i-1)*2*nPerInvolute + nPerInvolute + j] = Gears.InvoluteTooth.ix(g.base, btBase, ths[j])
        ys[(i-1)*2*nPerInvolute + nPerInvolute + j] = Gears.InvoluteTooth.iy(g.base, btBase, ths[j])
      end

    end
    xs[length(xs)] = xs[1] # close the gear
    ys[length(ys)] = ys[1]

    return (xs,ys)
  end
  @testitem "getToothProfilePoints" begin
    using UnitTypes
    g = GearANSI( PitchDiameter(Inch(2.9167)), 70, Degree(20) ) #sdpsi_S1268Z-024A070
    (xs,ys) = Gears.InvoluteTooth.getToothProfilePoints(g, nPerTooth=20)

    # inspect the plots produce by plotInvoluteConstruction and plotGearTeeth, if they look correct hard-code a few values
    # @show xs[1:3] last(xs)
    # @show ys[1:3] last(ys)
    @test isapprox( xs[1], Meter(.03566), atol=1e-4 )
    @test isapprox( xs[2], Meter(.03585), atol=1e-4 ) 
    @test isapprox( xs[3], Meter(.03606), atol=1e-4 ) 
    @test isapprox( last(xs), Meter(.03566), atol=1e-4 ) 
    @test isapprox( ys[1], Meter(.00201), atol=1e-4 )
    @test isapprox( ys[2], Meter(.00207), atol=1e-4 ) 
    @test isapprox( ys[3], Meter(.00214), atol=1e-4 ) 
    @test isapprox( last(ys), Meter(.00201), atol=1e-4 )
  end

  """
    $TYPEDSIGNATURES

    The values of the `length(knots)-degree-1` B-spline basis functions of `degree` over the full
    knot vector `knots` at parameter `u` (Cox-de Boor).
  """
  function bSplineBasis(knots::AbstractVector{<:Real}, degree::Int, u::Real)
    nKnots = length(knots)
    span = u >= knots[end] ? findlast(i -> knots[i] < knots[i+1], 1:nKnots-1) : findlast(i -> knots[i] <= u, 1:nKnots-1)
    basis = zeros(nKnots-1)
    basis[span] = 1.0
    for p in 1:degree
      for i in 1:nKnots-1-p # ascending, so basis[i+1] still holds the degree p-1 value
        a = knots[i+p] == knots[i] ? 0.0 : (u - knots[i]) / (knots[i+p] - knots[i]) * basis[i]
        b = knots[i+p+1] == knots[i+1] ? 0.0 : (knots[i+p+1] - u) / (knots[i+p+1] - knots[i+1]) * basis[i+1]
        basis[i] = a + b
      end
    end
    return basis[1:nKnots-degree-1]
  end

  """
    $TYPEDSIGNATURES

    The clamped, uniform knot vector of a B-spline of `degree` with `nPoles` poles: it starts at
    the first pole and ends at the last.
  """
  clampedKnots(nPoles::Int, degree::Int) = vcat(zeros(degree+1), [i/(nPoles-degree) for i in 1:nPoles-degree-1], ones(degree+1))

  """
    $TYPEDSIGNATURES

    Least-squares fit of a clamped, uniform B-spline of `degree` to `points` (`(x, y)` floats),
    passing through the first and last points exactly. Poles are added until no point lies
    farther than `tolerance` from the curve at its chord-length parameter, up to `maxPoles`.
    Returns `(poles, knots, deviation)`, `deviation` the largest such distance.
  """
  function fitBSpline(points::AbstractVector{<:NTuple{2,Real}}; degree::Int=3, tolerance::Real, maxPoles::Int=50)
    q = [points[k][j] for k in eachindex(points), j in 1:2]
    chords = [0; cumsum([hypot((q[k+1,:] .- q[k,:])...) for k in 1:size(q,1)-1])]
    us = chords ./ chords[end]
    for nPoles in degree+1:maxPoles
      knots = clampedKnots(nPoles, degree)
      basis = reduce(vcat, (bSplineBasis(knots, degree, u)' for u in us))
      poles = zeros(nPoles, 2)
      poles[1,:] = q[1,:]
      poles[end,:] = q[end,:]
      rhs = q .- basis[:,1] * poles[1:1,:] .- basis[:,end] * poles[end:end,:]
      poles[2:end-1,:] = basis[:,2:end-1] \ rhs
      deviation = maximum(hypot((basis*poles .- q)[k,:]...) for k in axes(q,1))
      if deviation <= tolerance || nPoles == maxPoles
        deviation <= tolerance || @warn "fitBSpline: $maxPoles poles leave a deviation of $deviation, above the tolerance $tolerance"
        return ([(poles[k,1], poles[k,2]) for k in 1:nPoles], knots, deviation)
      end
    end
  end
  @testitem "fitBSpline" begin
    # a quarter circle, which a cubic B-spline can only approximate
    ths = LinRange(0, π/2, 200)
    pts = [(cos(t), sin(t)) for t in ths]
    (poles, knots, deviation) = Gears.InvoluteTooth.fitBSpline(pts, tolerance=1e-6)
    @test deviation <= 1e-6
    @test poles[1] == pts[1] && poles[end] == pts[end]
    @test length(knots) == length(poles) + 3 + 1
    curve = [Gears.InvoluteTooth.evalBSpline(poles, knots, 3, u) for u in LinRange(0, 1, 1000)] # between the fitted points too
    @test all(p -> abs(hypot(p...) - 1) <= 1e-6, curve)
  end

  """
    $TYPEDSIGNATURES

    The point at parameter `u` of the B-spline of `degree` with `poles` (`(x, y)` floats) and full
    knot vector `knots`.
  """
  function evalBSpline(poles::AbstractVector{<:NTuple{2,Real}}, knots::AbstractVector{<:Real}, degree::Int, u::Real)
    basis = bSplineBasis(knots, degree, u)
    return (sum(basis .* first.(poles)), sum(basis .* last.(poles)))
  end

  """
    $TYPEDSIGNATURES

    The front flank (the involute at the smaller angle) of tooth 0 of gear `g`, centered on +x:
    the angle `al` where its involute leaves the base circle and the involute angles `thStart` and
    `thOutside` where the flank starts, at the root or base circle, whichever is larger, and ends,
    at the outside circle.
  """
  function frontFlank(g::AbstractGear)
    psi = Radian(acos(toBaseFloat(g.base.measure)/toBaseFloat(g.pitch.measure)))
    vpsi = Radian(tan(psi)) - psi
    gm = Radian(0)
    al = gm - toothAngularWidthAtPitchDiameter(g) - vpsi
    thStart = g.root.measure > g.base.measure ? findInvoluteAngleAtRadius(bd=g.base, gm=gm, al=al, rDesired=g.root.measure/2) : al
    thOutside = findInvoluteAngleAtRadius(bd=g.base, gm=gm, al=al, rDesired=g.outside.measure/2)
    return (al=al, thStart=thStart, thOutside=thOutside)
  end

  """
    $TYPEDSIGNATURES

    Returns the closed outline of gear `g`'s teeth as edges for ImagoForm's `sketchPath()`, in
    order, each edge starting where the one before ends, the points `(x, y)` lengths in the unit
    of `g.pitch`:
      * a flank is a cubic B-spline `(poles = …, degree = 3, knots = …)` fit to the involute, its
        poles within `tolerance` of it (`nSamples` points along the involute are fit),
      * a tip or root land is an exact arc `(start, through, end)` on the outside or root circle,
      * where the root circle is inside the base circle, a radial line `(start, end)` joins the
        flank's start on the base circle to the root circle (no fillet or undercut is modeled).

    The outline starts at the root of tooth 0's front flank, tooth 0 centered on +x, and runs
    counterclockwise: front flank up, tip arc, back flank down, root arc to the next tooth.
    The fit is numerical, the exact conversion of an involute to a B-spline is not derived.

    ```julia
      using Gears, UnitTypes, ImagoForm
      g = GearANSI(PitchDiameter(Inch(2.9167)), 70, Degree(20))
      s = sketch("XY")
      sketchPath(s, Gears.InvoluteTooth.toothProfileEdges(g), "lK")
    ```
  """
  function toothProfileEdges(g::AbstractGear; tolerance::AbstractLength=g.pitch.measure/1e5, nSamples::Int=100)
    unit = typeof(g.pitch.measure)
    asLength(p) = (convert(unit, Meter(p[1])), convert(unit, Meter(p[2])))
    polar(r, a) = (r*cos(a), r*sin(a))
    rotate(p, a) = (p[1]*cos(a) - p[2]*sin(a), p[1]*sin(a) + p[2]*cos(a))
    angleOf(p) = atan(p[2], p[1])
    arcEdge(r, a0, a1) = (asLength(polar(r, a0)), asLength(polar(r, (a0+a1)/2)), asLength(polar(r, a1)))
    splineEdge(poles, knots) = (poles=asLength.(poles), degree=3, knots=knots)

    # every tooth is tooth 0's front flank, rotated, and its mirror about the tooth's centerline
    (al, thStart, thOutside) = frontFlank(g)
    ths = LinRange(convert(Radian, thStart).value, convert(Radian, thOutside).value, nSamples)
    points = [(toBaseFloat(ix(g.base, al, Radian(th))), toBaseFloat(iy(g.base, al, Radian(th)))) for th in ths]
    (poles, knots, _) = fitBSpline(points, degree=3, tolerance=toBaseFloat(tolerance))
    mirrored = reverse([(p[1], -p[2]) for p in poles]) # back flank, outside to root

    rRoot = toBaseFloat(g.root.measure)/2
    rOutside = toBaseFloat(g.outside.measure)/2
    radial = rRoot < toBaseFloat(g.base.measure)/2
    aStart = angleOf(poles[1]) # < 0, the flank's start
    aOutside = angleOf(poles[end])
    pitchAngle = 2π/g.nTeeth

    edges = Any[]
    for i in 0:g.nTeeth-1
      gm = pitchAngle*i
      radial && push!(edges, (asLength(polar(rRoot, gm+aStart)), asLength(rotate(poles[1], gm))))
      push!(edges, splineEdge([rotate(p, gm) for p in poles], knots))
      aOutside < 0 && push!(edges, arcEdge(rOutside, gm+aOutside, gm-aOutside))
      push!(edges, splineEdge([rotate(p, gm) for p in mirrored], knots))
      radial && push!(edges, (asLength(rotate(mirrored[end], gm)), asLength(polar(rRoot, gm-aStart))))
      gm-aStart < gm+pitchAngle+aStart && push!(edges, arcEdge(rRoot, gm-aStart, gm+pitchAngle+aStart))
    end

    # the last edge ends where the first starts; make the closing point identical
    start = edges[1] isa NamedTuple ? edges[1].poles[1] : edges[1][1]
    closing = edges[end]
    if closing isa NamedTuple
      edges[end] = (poles=[closing.poles[1:end-1]; [start]], degree=closing.degree, knots=closing.knots)
    else
      edges[end] = (closing[1:end-1]..., start)
    end
    return edges
  end
  @testitem "toothProfileEdges" begin
    using UnitTypes
    endPoints(e) = e isa NamedTuple ? (e.poles[1], e.poles[end]) : (e[1], e[end])
    near(p, q) = isapprox(p[1], q[1], atol=1e-9) && isapprox(p[2], q[2], atol=1e-9)

    for (g, perTooth) in ((GearANSI(PitchDiameter(Inch(2.9167)), 70, Degree(20)), 4), # root circle outside the base circle
                          (GearANSI(PitchDiameter(Inch(0.75)), 18, Degree(20)), 6))   # root circle inside: radial lines
      tolerance = g.pitch.measure/1e5
      es = Gears.InvoluteTooth.toothProfileEdges(g, tolerance=tolerance)
      @test length(es) == g.nTeeth*perTooth
      @test count(e -> e isa NamedTuple, es) == 2*g.nTeeth
      @test endPoints(es[1])[1] isa NTuple{2,Inch}
      @test all(i -> near(endPoints(es[i])[2], endPoints(es[mod1(i+1, length(es))])[1]), eachindex(es)) # joined and closed
      @test endPoints(es[end])[2] === endPoints(es[1])[1]
      for e in es
        e isa NamedTuple && @test length(e.knots) == length(e.poles) + e.degree + 1
      end

      # the flanks lie on the involute: at radius r the front flank of tooth 0 is at polar angle al + t - atan(t), t = sqrt((r/rb)^2-1)
      front = es[findfirst(e -> e isa NamedTuple, es)]
      poles = [(toBaseFloat(p[1]), toBaseFloat(p[2])) for p in front.poles]
      al = convert(Radian, Gears.InvoluteTooth.frontFlank(g).al).value
      rb = toBaseFloat(g.base.measure)/2
      tol = toBaseFloat(tolerance)
      errors = map(LinRange(0, 1, 2000)) do u
        p = Gears.InvoluteTooth.evalBSpline(poles, front.knots, front.degree, u)
        r = hypot(p...)
        t = sqrt(max((r/rb)^2 - 1, 0))
        r*abs(atan(p[2], p[1]) - (al + t - atan(t)))
      end
      @test maximum(errors) <= 2*tol # the angular error is along the circle, not normal to the flank
      @test isapprox(hypot(poles[end]...), toBaseFloat(g.outside.measure)/2, atol=1e-12)
    end
  end

  """
    $TYPEDSIGNATURES

    Writes a file of points tracing the outer edge of the gear teeth.

    * `g` the Gear to write
    * `fileName` optional file name, if not provided will be named "gearProfilePoints_diametralPitch_nTeeth"*fileExtension
    * `fileExtension` as below
    * `nPerTooth` the number of points to write per tooth
    * `unitType` the unit to save the points in from UnitTypes

    The file format is given by the file extension in `fileName` or `fileExtension`.
    Suported file types are:
    * tsv==txt = tab-separated values
    * csv = comma-separated values
    * sldcrv = Solidworks Curve format having rows of Xin Yin Zin, where XYZ are the float positions and 'in' the linear unit. As the tooth profile is XY, Z = 0.

    ```julia
      using Gears
      using UnitTypes
      g = GearANSI( PitchDiameter(Inch(2.9167)), 70, Degree(20) )
      Gears.InvoluteTooth.writeToothProfilePoints(g, fileName="gear70.csv", unitType=CentiMeter)
      Gears.InvoluteTooth.writeToothProfilePoints(g, fileName="gear70", fileExtension=".txt", unitType=Inch)
    ```
  """
  function writeToothProfilePoints(g::Gears.AbstractGear; fileName::String="", fileExtension::String=splitext(fileName)[2], nPerTooth::Int=100, unitType::Type{T}=AbstractLength) where T<:AbstractLength
    (xs, ys) = getToothProfilePoints(g, nPerTooth=nPerTooth)

    # determine the file format by the given extension
    if fileName=="" 
      if fileExtension==""
        fileExtension = ".txt"
      end
      fileName = "gearProfilePoints_$(g.diametral)_$(g.nTeeth)"*fileExtension
    end

    if splitext(fileName)[2] == ""
      fileName = fileName * fileExtension
    end

    #now emit the points in the format expected by CAD
    zs = xs *0

    # which unit to emit?
    # ys = convert(typeof(xs[1]), ys)
    if unitType == AbstractLength #default
      xs = map(x -> convert(MilliMeter,x), xs)
      ys = map(x -> convert(MilliMeter,x), ys)
    else
      xs = map(x -> convert(unitType,x), xs)
      ys = map(x -> convert(unitType,x), ys)
    end

    un = abbreviation(xs[1])

    open(fileName, "w") do f
      if lowercase(fileExtension) == ".tsv" || lowercase(fileExtension) == ".txt"
        write(f, Gears.gear2String(g)*"\n" )
        write(f,"x[$un]\ty[$un]\n")
        for i in eachindex(xs)
          write(f, @sprintf("%3.3f\t%3.3f\n", xs[i].value, ys[i].value))
        end

      elseif lowercase(fileExtension) == ".csv"
        write(f, Gears.gear2String(g)*"\n" )
        write(f,"x[$un],y[$un]\n")
        for i in eachindex(xs)
          write(f, @sprintf("%3.3f,%3.3f\n", xs[i].value, ys[i].value))
        end

      elseif fileExtension == lowercase(".sldcrv")
        for i in eachindex(xs)
          #solidworks format: 25mmTAB0mmTAB0mmCRLF
          write(f, "$(xs[i].value)$un\t$(ys[i].value)$un\t$(zs[i].value)$un\r\n") # inches, choose unit by?
        end
      else
        throw(ArgumentError("File extension [$fileExtension] is not known to Gears.InvoluteTooth.writeToothProfilePoints()"))
      end
    end #open
  end
  @testitem "writeToothProfilePoints to files" begin
    # to test, check that the file exists and the first line after the header is correct
    using UnitTypes
    g = GearANSI( PitchDiameter(Inch(2.9167)), 70, Degree(20) ) #sdpsi_S1268Z-024A070

    tDir = mktempdir()
    println("Test folder is $tDir")

    tPath = joinpath(tDir, "testProfilePoints.txt") 
    Gears.InvoluteTooth.writeToothProfilePoints(g, fileName=tPath)
    @test isfile(tPath)
    open(tPath, "r") do fid
      l1 = readline(fid)
      l2 = readline(fid)
      l3 = readline(fid)
      # @test l3 == "34.787\t-8.106" #as mm
    end

    tPath = joinpath(tDir, "testProfilePoints.tsv") 
    Gears.InvoluteTooth.writeToothProfilePoints(g, fileName=tPath, unitType=CentiMeter)
    @test isfile(tPath)
    open(tPath, "r") do fid
      l1 = readline(fid)
      l2 = readline(fid)
      l3 = readline(fid)
      # @test l3 == "3.479\t-0.811" #as cm
    end

    tPath = joinpath(tDir, "testProfilePoints.csv") 
    Gears.InvoluteTooth.writeToothProfilePoints(g, fileName=tPath, fileExtension=".csv", unitType=Inch)
    @test isfile(tPath)
    open(tPath, "r") do fid
      l1 = readline(fid)
      l2 = readline(fid)
      l3 = readline(fid)
      # @test l3 == "1.370,-0.319" # as inch
    end

    tPath = joinpath(tDir, "testProfilePoints.tsv") 
    Gears.InvoluteTooth.writeToothProfilePoints(g, fileName=tPath, fileExtension=".sldcrv")
    @test isfile(tPath)
    open(tPath, "r") do fid
      l1 = readline(fid)
      # @test l1 == "34.78722899491671mm\t-8.105983123125842mm\t0.0mm"
    end   
  end
  # =#

  """
    $TYPEDSIGNATURES

    Returns x,y arrays for an arc between angles.
  """
  function arcXY(; r::AbstractLength, a0::AbstractAngle, a1::AbstractAngle, n=100)
    ths = LinRange(convert(Radian,a0).value, convert(Radian,a1).value, n) 
    xs = r.value .*cos.(ths)
    ys = r.value .*sin.(ths)
    return (xs,ys)
  end

  """
    $TYPEDSIGNATURES

    Plots the arc between angles.
  """
  function plotArc(; axs, r::AbstractLength, a0::AbstractAngle, a1::AbstractAngle, n=100, label="", linecolor=:gray, linestyle=:solid, fontsize=10)
    (xs,ys) = arcXY(r=r, a0=a0, a1=a1, n=n)
    lines!(axs, xs, ys, color=linecolor, linestyle=linestyle)
    if label != ""
      text!(axs, r.value*cos(a0), r.value*sin(a0), text=label, color=linecolor, fontsize=fontsize, align=(:left,:top) ) #place near a0
    end
    return (xs,ys)
  end

  """
    $TYPEDSIGNATURES

    Plots an involute of the circle.
  """
  function plotInvolute(; bd::BaseDiameter, al::AbstractAngle, thMax::AbstractAngle, axs=nothing, linecolor=:blue, linestyle=:solid)
    if isnothing(axs)
      fig = Figure(backgroundcolor="#bbb", size=(1000,1000))
      ax = Axis(fig[1,1], xlabel="X", ylabel="Y", aspect=DataAspect())
    else
      ax = axs
    end

    ths = Radian.(LinRange(convert(Radian,al).value, convert(Radian,thMax).value, 100))
    xs = zeros(length(ths))
    ys = zeros(length(ths))
    for i = eachindex(ths)
      xs[i] = Gears.InvoluteTooth.ix(bd, al, ths[i]).value #again just take the raw value, waiting for unit-aware graphs
      ys[i] = Gears.InvoluteTooth.iy(bd, al, ths[i]).value
    end

    l = lines!(ax,xs,ys, color=linecolor, linestyle=linestyle)

    if isnothing(axs)
      display(GLMakie.Screen(), fig)
    end

    return l
  end

  """
    $TYPEDSIGNATURES

    Plots two lines that explain the construction of the involute at the given angle.
  """
  function plotInvoluteConstruction(; bd::BaseDiameter, al::AbstractAngle, th::AbstractAngle, axs=nothing, linecolor=:gray, linestyle=:solid)
    if isnothing(axs)
      fig = Figure(backgroundcolor="#bbb", size=(1000,1000))
      ax = Axis(fig[1,1], xlabel="X", ylabel="Y", aspect=DataAspect())
    else
      ax = axs
    end
    r = bd.measure.value/2 # take in the units given for now; on rewrite I should establish a unit for the graph and convert all

    xs = [0, r*cos(th), ix(bd,al,th).value]
    ys = [0, r*sin(th), iy(bd,al,th).value]
    l = lines!(ax, xs,ys, color=linecolor, linestyle=linestyle)

    if isnothing(axs)
      display(GLMakie.Screen(), fig)
    end

    return l
  end

  """
    $TYPEDSIGNATURES

    Plots an arc between `aMin` and `aMax` at radius `r`.
  """
  function plotAngleArc(; axs, r::AbstractLength, aMax::AbstractAngle, aMin::AbstractAngle=Radian(0), label="angleArc@$aMax", aLabel::AbstractAngle=aMax/2, linecolor=:gray, linestyle=:solid, fontsize=10)
    ths = Radian.(LinRange(convert(Radian,aMin).value, convert(Radian,aMax).value, 100))
    xs = r.value .* cos.(ths)
    ys = r.value .* sin.(ths)
    s = lines!(axs, xs, ys, color=linecolor, linestyle=linestyle)
    text!(axs, r.value*cos(aLabel), r.value*sin(aLabel), text=label, color=linecolor, fontsize=fontsize, align=(:left,:bottom) )
    return s
  end

  """
    $TYPEDSIGNATURES

    Plots a radial line of length `r` at angle `a` and an arc from 0 to `a` at radius `rAngle`.
  """
  function plotAngleLine(;axs, r::AbstractLength, a::AbstractAngle, rAngle::AbstractLength=r*.8, label="", linecolor=:gray, linestyle=:solid, fontsize=10)
    plotAngleArc(axs=axs, r=rAngle, aMax=a, aMin=Radian(0), label=label )
    lines!(axs, [0,r.value*cos(a)], [0,r.value*sin(a)], color=linecolor, linestyle=linestyle, label=label)
    # if label != ""
    #   text!(axs, r.value/2*cos(a), r.value/2*sin(a), text=label, color=linecolor, fontsize=fontsize, align=(:left,:top) )
    # end
  end

  """
    $TYPEDSIGNATURES

    Draws an annottated plot showing the key geometric relations involved in the construction of tooth `toothNumber` of gear `g`.
  """
  function plotInvoluteConstruction(g::AbstractGear, toothNumber=Int(round(g.nTeeth/8)), fig=nothing )
    un = Inch #unit for x and y

    # println("\n>>Gear base[$(g.base)] root[$(g.root)] pitch[$(g.pitch)] outside[$(g.outside)]")
    if isnothing(fig)
      fig = Figure(backgroundcolor="#bbb", size=(1000,1000))
      axs = Axis(fig[1,1], xlabel="X[$(abbreviation(un(1)))]", ylabel="Y[$(abbreviation(un(1)))]", title=string(g), aspect=DataAspect())
    else
      # axs = Axis(fig) #assume that fig has only one axis?
      axs = fig[1,1]
    end
    
    gm = gamma(g.nTeeth, toothNumber) #gamma is the tooth centerline
    gmExtra = Radian(0.2)
    plotArc(axs=axs, r=g.base.measure/2, a0=gm-gmExtra, a1=gm+gmExtra, label="base", linecolor=:black)
    plotArc(axs=axs, r=g.root.measure/2, a0=gm-gmExtra, a1=gm+gmExtra, label="root", linecolor=:blue)
    plotArc(axs=axs, r=g.pitch.measure/2, a0=gm-gmExtra, a1=gm+gmExtra, label="pitch", linecolor=:green)
    plotArc(axs=axs, r=g.outside.measure/2, a0=gm-gmExtra, a1=gm+gmExtra, label="outside", linecolor=:red) # = addendum circle

    ###############################################################################################
    # the first involute on the <gm side of the tooth, located on the base circle by alpha
    # the alpha angles locate the point on the base circle where a tangent line is perpendicular to the involute
    psi = Radian(acos(toBaseFloat(g.base.measure)/toBaseFloat(g.pitch.measure)))
    vpsi = Radian(tan(psi))-psi

    alPitch = gm - toothAngularWidthAtPitchDiameter(g) #cf fig2.4 2012Dooner
    alBase = alPitch - vpsi 
    thPitch = alPitch + psi 
    thOutside = findInvoluteAngleAtRadius(bd=g.base, gm=gm, al=alBase, rDesired=g.outside.measure/2) # this is the angle of the involute tip at the outside diameter

    plotInvolute(axs=axs, bd=g.base, al=alBase, thMax=thOutside, linecolor=:orange)

    ro = g.outside.measure/2 #a reference for spacing the labels
    plotAngleLine(axs=axs, r=g.outside.measure/2, rAngle=ro*.60, a=gm, linecolor=:red, label="γ")
    plotAngleLine(axs=axs, r=g.pitch.measure/2, rAngle=ro*.57, a=alPitch, linecolor=:gray50, label="αPitch" )
    plotAngleLine(axs=axs, r=g.base.measure/2, rAngle=ro*.54, a=alBase, linecolor=:gray50, label="αBase" )
    plotArc(axs=axs, r=ro*.56, a0=alPitch, a1=thPitch, label="ψ", linecolor=:aqua)
    plotArc(axs=axs, r=ro*.55, a0=alBase, a1=alPitch, label="vψ", linecolor=:lightblue)

    plotInvoluteConstruction(axs=axs, bd=g.base, al=alBase, th=thPitch, linecolor=:orange)

    ###############################################################################################
    #now plot the other side of the tooth
    btPitch = gm + toothAngularWidthAtPitchDiameter(g)
    btBase = btPitch + vpsi
    thOutside = findInvoluteAngleAtRadius(bd=g.base, gm=gm, al=btBase, rDesired=g.outside.measure/2) # this is the angle of the involute tip at the outside diameter

    plotAngleLine(axs=axs, r=g.pitch.measure/2, rAngle=ro*.48, a=btPitch, linecolor=:gray80, label="βPitch" )
    plotAngleLine(axs=axs, r=g.base.measure/2, rAngle=ro*.51, a=btBase, linecolor=:gray80, label="βBase" )

    plotInvolute(axs=axs, bd=g.base, al=btBase, thMax=thOutside, linecolor=:magenta)
    thBtPitch = btPitch - psi 
    plotInvoluteConstruction(axs=axs, bd=g.base, al=btBase, th=thBtPitch, linecolor=:magenta)

    rt = ro*1.1
    (xs,ys) = plotArc(axs=axs, r=rt, a0=alPitch, a1=btPitch, label="t = π/N", linecolor=:gray70)
    lines!(axs, [xs[1],ix(g.base,alBase,thPitch).value], [ys[1],iy(g.base,alBase,thPitch).value], color=:gray70)
    lines!(axs, [last(xs),ix(g.base,btBase,thBtPitch).value], [last(ys),iy(g.base,btBase,thBtPitch).value], color=:gray70)

    return fig
  end
  @testitem "plotInvoluteConstruction" begin
    # using UnitTypes
    # using GLMakie
    # GLMakie.closeall()
    # GLMakie.activate!(decorated=true, focus_on_show=true) # https://docs.makie.org/stable/explanations/backends/glmakie/index.html#activation_and_screen_config
    # g = GearANSI( PitchDiameter(Inch(2.9167)), 70, Degree(20) ) #sdpsi_S1268Z-024A070
    # Gears.InvoluteTooth.plotInvoluteConstruction(g)

    # save("w:/sync/mechgits/julia/Gears/involuteConstruction.png", fig) # GLMakie can only save png
    # DataInspector(fig, transparency=true, backgroundcolor=RGBAf(1,1,1,0.5)) # https://docs.makie.org/stable/explanations/inspector/index.html
    # display(GLMakie.Screen(), fig) # note the window only lasts as long as the julia session
    @test true
  end

  """
    $TYPEDSIGNATURES

    Plots all teeth and valleys for gear `g` about 0,0.
  """
  function plotGearTeeth( g::AbstractGear, fig=nothing)
    un = Inch #unit for x and y

    if isnothing(fig)
      fig = Figure(backgroundcolor="#bbb", size=(1000,1000))
      axs = Axis(fig[1,1], xlabel="X[$(abbreviation(un(1)))]", ylabel="Y[$(abbreviation(un(1)))]", title=string(g), aspect=DataAspect())
    else
      # axs = Axis(fig) #assume that fig has only one axis?
      axs = fig[1,1]
    end

    (xs,ys) = getToothProfilePoints(g)

    xs = map(x -> convert(un,x).value, xs)
    ys = map(x -> convert(un,x).value, ys)
    lines!(axs, xs, ys)

    return fig
  end 
  @testitem "plotGearTeeth" begin
    # using UnitTypes
    # using GLMakie
    # GLMakie.closeall()
    # GLMakie.activate!(decorated=true, focus_on_show=true) # https://docs.makie.org/stable/explanations/backends/glmakie/index.html#activation_and_screen_config
    # g = GearANSI( PitchDiameter(Inch(2.9167)), 70, Degree(20) ) #sdpsi_S1268Z-024A070

    # fig = Gears.InvoluteTooth.plotGearTeeth(g)
    # # fig = Gears.InvoluteTooth.plotInvoluteConstruction(g, 10, fig)
    # # save("w:/sync/mechgits/julia/Gears/gear.png", fig) # GLMakie can only save png

    # DataInspector(fig, transparency=true, backgroundcolor=RGBAf(1,1,1,0.5)) # https://docs.makie.org/stable/explanations/inspector/index.html
    # display(GLMakie.Screen(), fig) # note the window only lasts as long as the julia session
    @test true
  end
end #InvoluteTooth
