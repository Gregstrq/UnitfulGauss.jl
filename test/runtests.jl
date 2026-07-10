using Test
using Unitful
using UnitfulGauss

@testset "Gaussian unit string macro" begin
    @test ug"C" == UnitfulGauss.Cᵍ
    @test ug"statC" == UnitfulGauss.statCᵍ
    @test ug"V/cm" == UnitfulGauss.Vᵍ / Unitful.cm
    @test ug"T" == UnitfulGauss.Tᵍ
    @test ug"m" == Unitful.m
end

@testset "Unit translation helpers" begin
    @test to_gauss(3) == 3
    @test to_si(3) == 3

    @test to_gauss(u"C") == UnitfulGauss.Cᵍ
    @test to_gauss(u"sqrt(V^2)/cm^2") == sqrt(UnitfulGauss.Vᵍ^2) / Unitful.cm^2
    @test to_gauss(2u"Wb") == 2UnitfulGauss.Wbᵍ

    @test to_si(UnitfulGauss.Cᵍ) == Unitful.C
    @test to_si(sqrt(UnitfulGauss.Vᵍ^2) / Unitful.cm^2) == sqrt(Unitful.V^2) / Unitful.cm^2
    @test to_si(2UnitfulGauss.Wbᵍ) == 2Unitful.Wb

    @test to_gauss(Unitful.cm / Unitful.s) == Unitful.cm / Unitful.s
    @test to_si(Unitful.cm / Unitful.s) == Unitful.cm / Unitful.s
    @test to_gauss(Unitful.rad) == Unitful.rad
    @test to_si(Unitful.rad) == Unitful.rad
    @test to_gauss(Unitful.°C) == Unitful.°C
    @test to_si(Unitful.°C) == Unitful.°C
end

@testset "Gaussian electromagnetic dimensions" begin
    @test typeof(UnitfulGauss.statCᵍ) <: UnitfulGauss.ChargeFreeUnits
    @test typeof(UnitfulGauss.Cᵍ) <: UnitfulGauss.ChargeFreeUnits
    @test typeof(UnitfulGauss.Aᵍ) <: UnitfulGauss.CurrentFreeUnits
    @test typeof(UnitfulGauss.Vᵍ) <: UnitfulGauss.VoltageFreeUnits
    @test typeof(UnitfulGauss.Ωᵍ) <: UnitfulGauss.ElectricalResistanceFreeUnits
    @test typeof(UnitfulGauss.Sᵍ) <: UnitfulGauss.ElectricalConductanceFreeUnits
    @test typeof(UnitfulGauss.Fᵍ) <: UnitfulGauss.CapacitanceFreeUnits
    @test typeof(UnitfulGauss.Hᵍ) <: UnitfulGauss.InductanceFreeUnits
    @test typeof(UnitfulGauss.Gaussᵍ) <: UnitfulGauss.BFieldFreeUnits
    @test typeof(UnitfulGauss.Oeᵍ) <: UnitfulGauss.HFieldFreeUnits
    @test typeof(UnitfulGauss.Mxᵍ) <: UnitfulGauss.MagneticFluxFreeUnits
    @test typeof(UnitfulGauss.Tᵍ) <: UnitfulGauss.BFieldFreeUnits
    @test typeof(UnitfulGauss.Wbᵍ) <: UnitfulGauss.MagneticFluxFreeUnits
    @test typeof(ug"statC*cm") <: UnitfulGauss.ElectricDipoleMomentFreeUnits
    @test typeof(ug"statC*cm^2") <: UnitfulGauss.ElectricQuadrupoleMomentFreeUnits
    @test typeof(ug"erg/Gauss") <: UnitfulGauss.MagneticDipoleMomentFreeUnits
    @test typeof(ug"cm^2") <: UnitfulGauss.AreaFreeUnits
end

@testset "Physical constants" begin
    @test Unitful.unit(UnitfulGauss.c0) == Unitful.cm / Unitful.s
    @test Unitful.unit(UnitfulGauss.q) == UnitfulGauss.statCᵍ
    @test Unitful.unit(UnitfulGauss.G) == Unitful.cm^3 / Unitful.g / Unitful.s^2
    @test Unitful.unit(UnitfulGauss.h) == Unitful.erg * Unitful.s
    @test Unitful.unit(UnitfulGauss.Φ0) == UnitfulGauss.Wbᵍ
    @test UnitfulGauss.μB ≈ uconvert(ug"erg/Gauss", UnitfulGauss.q*UnitfulGauss.ħ/(2UnitfulGauss.me*UnitfulGauss.c0)) 
    @test Unitful.unit(UnitfulGauss.R∞) == inv(Unitful.cm)
end
