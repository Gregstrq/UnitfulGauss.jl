module UnitfulGauss

using Reexport
@reexport using Unitful

import Unitful: @derived_dimension, @unit, sortexp, prefix, abbr, power,
                𝐋, 𝐌, 𝐓, 𝚯, 𝐉, 𝐍,
                cm, g, erg, dyn, s, K, mol

for dim_name in ["Area", "Volume", "Density", "Frequency", "Velocity", "Acceleration",
                 "Force", "Pressure", "Energy", "Momentum", "Power", "Action", "DynamicViscosity",
                 "KinematicViscosity", "Wavenumber", "Molarity", "Molality", "MolarMass", "MassFlow", "MolarFlow", "VolumeFlow"],
    suffix in ["", "Units", "FreeUnits"]
    name = Symbol(dim_name, suffix)
    Core.eval(@__MODULE__, :(import Unitful: $name))
    if VERSION>=v"1.11"
        Core.eval(@__MODULE__, Expr(:public, name))
    end
end
function __init__()
    Unitful.register(UnitfulGauss)
    Unitful.preferunits(cm, g)
end

export @ug_str, to_gauss, to_si

const _to_gauss_dict = Dict{Symbol, Symbol}(:statC=>:statCᵍ)
for s in (:C, :A, :V, :Ω, :S, :F, :H, :Gauss, :Oe, :Mx, :T, :Wb),
        prefix in Unitful.si_prefixes
    key = Symbol(prefix, s)
    value = Symbol(key, :ᵍ)
    push!(_to_gauss_dict, key=>value)
end
const _to_si_dict = Dict(value => key for (key, value) in _to_gauss_dict)

function _map_units(ex, map_dict)
    ex isa Symbol && return get(map_dict, ex, ex)
    ex isa Expr || return ex
    Expr(ex.head, (_map_units(arg, map_dict) for arg in ex.args)...)
end

function _lookup_unitmods()
    unitmods = [Unitful]
    for m in Unitful.unitmodules
        if m !== Unitful && m !== UnitfulGauss
            push!(unitmods, m)
        end
    end
    push!(unitmods, UnitfulGauss)
    unitmods
end

"    @ug_str(unit)

Parse a unit expression like `Unitful.@u_str`, but prefer electromagnetic
units with Gaussian dimensions from `UnitfulGauss` for symbols such as `C`, `V`, `Gauss`, and `Wb`.

Examples:
```julia
1u\"cm\" / u\"s\"
1ug\"C/s\"
```

See also: [`UnitfulGauss.to_gauss`](@ref), [`UnitfulGauss.to_si`](@ref)."
macro ug_str(unit)
    ex = _map_units(Meta.parse(unit), _to_gauss_dict)
    esc(Unitful.lookup_units(_lookup_unitmods(), ex))
end


#   This function overrides the pretty printing of powers that show(io, x::UnitLike)
#   has on MacOs system. 
function _parse_units(u::Unitful.FreeUnits)
    io = IOBuffer(sizehint=8)
    isfirst = true
    for y in sortexp(u)
        isfirst || print(io, "*")
        print(io, prefix(y))
        print(io, abbr(y))
        print(io, power(y)==1//1 ? "" : "^($(power(y)))")
        isfirst = false
    end
    return Meta.parse(String(take!(io)))
end
#_parse_units(u::Unitful.FreeUnits) = Meta.parse(replace(u|>string|>strip, r"\s+" => "*"))

_translate_units(u::Unitful.FreeUnits, map_dict::Dict{Symbol,Symbol}) = _map_units(_parse_units(u), map_dict)

_eval_units(ex) = Core.eval(@__MODULE__, Unitful.lookup_units(_lookup_unitmods(), ex))

"    to_gauss(x)

Translate SI electromagnetic unit symbols in `x` to their Gaussian counterparts.
Numbers are returned unchanged, unit inputs return units, and quantity inputs
return quantities with the same numeric value and translated units.

This is a symbolic unit-system translation; it does not rescale the numeric value.

Examples:
```julia
to_gauss(u\"C\") == ug\"C\"
to_gauss(3u\"V/cm\") == 3ug\"V/cm\"
```

See also: [`UnitfulGauss.@ug_str`](@ref), [`UnitfulGauss.to_si`](@ref)."
to_gauss(x::Number) = x
to_gauss(x::Unitful.FreeUnits{N,D, <:Unitful.Affine}) where {N,D} = x
to_gauss(u::Unitful.FreeUnits) = _eval_units(_translate_units(u, _to_gauss_dict))
to_gauss(x::Unitful.AbstractQuantity) = Unitful.ustrip(x) * to_gauss(Unitful.unit(x))

"    to_si(x)

Translate Gaussian electromagnetic unit symbols in `x` back to their SI-named
counterparts. Numbers are returned unchanged, unit inputs return units, and
quantity inputs return quantities with the same numeric value and translated units.

This is a symbolic unit-system translation; it does not rescale the numeric value.

Examples:
```julia
to_si(ug\"C\") == u\"C\"
to_si(3ug\"V/cm\") == 3u\"V/cm\"
```

See also: [`UnitfulGauss.@ug_str`](@ref), [`UnitfulGauss.to_gauss`](@ref)."
to_si(x::Number) = x
to_si(x::Unitful.FreeUnits{N,D, <:Unitful.Affine}) where {N,D} = x
to_si(u::Unitful.FreeUnits) = _eval_units(_translate_units(u, _to_si_dict))
to_si(x::Unitful.AbstractQuantity) = Unitful.ustrip(x) * to_si(Unitful.unit(x))

# Gaussian electromagnetic dimensions expressed only in mechanical dimensions.
@derived_dimension Charge                   sqrt(𝐌*𝐋^3)/𝐓 true
@derived_dimension Current                  sqrt(𝐌*𝐋^3)/𝐓^2 true
@derived_dimension Voltage                  sqrt(𝐌*𝐋)/𝐓 true
@derived_dimension ElectricalResistance     𝐓/𝐋 true
@derived_dimension ElectricalResistivity    𝐓 true
@derived_dimension ElectricalConductance    𝐋/𝐓 true
@derived_dimension ElectricalConductivity   inv(𝐓) true
@derived_dimension Capacitance              𝐋 true
@derived_dimension Inductance               𝐓^2/𝐋 true
@derived_dimension MagneticFlux             sqrt(𝐌*𝐋^3)/𝐓 true
@derived_dimension DField                   sqrt(𝐌/𝐋)/𝐓 true
@derived_dimension EField                   sqrt(𝐌/𝐋)/𝐓 true
@derived_dimension HField                   sqrt(𝐌/𝐋)/𝐓 true
@derived_dimension BField                   sqrt(𝐌/𝐋)/𝐓 true
@derived_dimension ElectricDipoleMoment     sqrt(𝐌*𝐋^5)/𝐓 true
@derived_dimension ElectricQuadrupoleMoment sqrt(𝐌*𝐋^7)/𝐓 true
@derived_dimension MagneticDipoleMoment     sqrt(𝐌*𝐋^5)/𝐓 true

# Gaussian electromagnetic units in terms of mechanical CGS units.
"    UnitfulGauss.statC
\nThe statcoulomb, an electrostatic CGS unit of electric charge, expressed in terms of
Unitful's SI-dimensional coulomb.
\nDimension: `Unitful.𝐈` `Unitful.𝐓`.
\nSee also: `Unitful.C`, [`UnitfulGauss.statCᵍ`](@ref)."
@unit statC  "statC"  StatCoulomb       (1 // 2_997_924_580) * Unitful.C false
"    UnitfulGauss.statCᵍ
\nThe statcoulomb, a Gaussian electrostatic CGS unit of electric charge, defined as
sqrt(dyn) × cm.
\nDimension: sqrt(𝐌 𝐋^3) 𝐓^-1.
\nSee also: `Unitful.dyn`, `Unitful.cm`, [`UnitfulGauss.Cᵍ`](@ref)."
@unit statCᵍ "statCᵍ" StatCoulomb_gauss 1 * sqrt(dyn) * cm false
"    UnitfulGauss.Cᵍ
\nThe coulomb represented as a Gaussian unit of electric charge, defined as
2,997,924,580 statCᵍ.
\nDimension: sqrt(𝐌 𝐋^3) 𝐓^-1.
\nSee also: [`UnitfulGauss.statCᵍ`](@ref)."
@unit Cᵍ     "Cᵍ"     Coulomb_gauss     2_997_924_580 * statCᵍ true true
"    UnitfulGauss.Aᵍ
\nThe ampere represented as a Gaussian unit of electric current, defined as 1 Cᵍ / s.
\nDimension: sqrt(𝐌 𝐋^3) 𝐓^-2.
\nSee also: [`UnitfulGauss.Cᵍ`](@ref), `Unitful.s`."
@unit Aᵍ     "Aᵍ"     Ampere_gauss      (1 * Cᵍ) / Unitful.s true true
"    UnitfulGauss.Vᵍ
\nThe volt represented as a Gaussian unit of electric potential, defined as
10,000,000 erg / Cᵍ.
\nDimension: sqrt(𝐌 𝐋) 𝐓^-1.
\nSee also: `Unitful.erg`, [`UnitfulGauss.Cᵍ`](@ref)."
@unit Vᵍ     "Vᵍ"     Volt_gauss        (10_000_000 * erg) / Cᵍ true true
"    UnitfulGauss.Ωᵍ
\nThe ohm represented as a Gaussian unit of electrical resistance, defined as 1 Vᵍ / Aᵍ.
\nDimension: 𝐓 𝐋^-1.
\nSee also: [`UnitfulGauss.Vᵍ`](@ref), [`UnitfulGauss.Aᵍ`](@ref)."
@unit Ωᵍ     "Ωᵍ"     Ohm_gauss         (1 * Vᵍ) / Aᵍ true true
"    UnitfulGauss.Sᵍ
\nThe siemens represented as a Gaussian unit of electrical conductance, defined as 1 Ωᵍ^-1.
\nDimension: 𝐋 𝐓^-1.
\nSee also: [`UnitfulGauss.Ωᵍ`](@ref)."
@unit Sᵍ     "Sᵍ"     Siemens_gauss     1 / Ωᵍ true true
"    UnitfulGauss.Fᵍ
\nThe farad represented as a Gaussian unit of capacitance, defined as 1 Cᵍ / Vᵍ.
\nDimension: 𝐋.
\nSee also: [`UnitfulGauss.Cᵍ`](@ref), [`UnitfulGauss.Vᵍ`](@ref)."
@unit Fᵍ     "Fᵍ"     Farad_gauss       (1 * Cᵍ) / Vᵍ true true
"    UnitfulGauss.Hᵍ
\nThe henry represented as a Gaussian unit of inductance, defined as
10,000,000 erg / Aᵍ^2.
\nDimension: 𝐓^2 𝐋^-1.
\nSee also: `Unitful.erg`, [`UnitfulGauss.Aᵍ`](@ref)."
@unit Hᵍ     "Hᵍ"     Henry_gauss       (10_000_000 * erg) / Aᵍ^2 true true
"    UnitfulGauss.Gaussᵍ
\nThe gauss, a Gaussian CGS unit of magnetic B-field strength, defined as sqrt(dyn) / cm.
\nDimension: sqrt(𝐌 𝐋^-1) 𝐓^-1.
\nSee also: `Unitful.dyn`, `Unitful.cm`, [`UnitfulGauss.Tᵍ`](@ref)."
@unit Gaussᵍ "Gaussᵍ" Gauss_gauss       1 * sqrt(dyn) / cm true true
"    UnitfulGauss.Oeᵍ
\nThe oersted, a Gaussian CGS unit of magnetic H-field strength, defined as 1 Gaussᵍ.
\nDimension: sqrt(𝐌 𝐋^-1) 𝐓^-1.
\nSee also: [`UnitfulGauss.Gaussᵍ`](@ref)."
@unit Oeᵍ    "Oeᵍ"    Oersted_gauss     1 * Gaussᵍ true true
"    UnitfulGauss.Mxᵍ
\nThe maxwell, a Gaussian CGS unit of magnetic flux, defined as 1 Gaussᵍ × cm^2.
\nDimension: sqrt(𝐌 𝐋^3) 𝐓^-1.
\nSee also: [`UnitfulGauss.Gaussᵍ`](@ref), `Unitful.cm`, [`UnitfulGauss.Wbᵍ`](@ref)."
@unit Mxᵍ    "Mxᵍ"    Maxwell_gauss     (1 * Gaussᵍ) * cm^2 true true
"    UnitfulGauss.Tᵍ
\nThe tesla represented as a Gaussian unit of magnetic B-field strength, defined as
10,000 Gaussᵍ.
\nDimension: sqrt(𝐌 𝐋^-1) 𝐓^-1.
\nSee also: [`UnitfulGauss.Gaussᵍ`](@ref)."
@unit Tᵍ     "Tᵍ"     Tesla_gauss       10_000 * Gaussᵍ true true
"    UnitfulGauss.Wbᵍ
\nThe weber represented as a Gaussian unit of magnetic flux, defined as
100,000,000 Mxᵍ.
\nDimension: sqrt(𝐌 𝐋^3) 𝐓^-1.
\nSee also: [`UnitfulGauss.Mxᵍ`](@ref)."
@unit Wbᵍ    "Wbᵍ"    Weber_gauss       100_000_000 * Mxᵍ true true


# Physical constants in Gaussian/CGS units.
"    UnitfulGauss.c0
\nThe speed of light in vacuum, converted from `Unitful.c0` to cm / s.
\nDimension: 𝐋 𝐓^-1.
\nSee also: `Unitful.c0`, `Unitful.cm`, `Unitful.s`."
const c0 = Unitful.uconvert(cm / s, Unitful.c0)

"    UnitfulGauss.q
\nThe elementary charge, represented in Gaussian statcoulombs.
\nDimension: sqrt(𝐌 𝐋^3) 𝐓^-1.
\nSee also: `Unitful.q`, [`UnitfulGauss.statCᵍ`](@ref)."
const q = Unitful.uconvert(statCᵍ, Unitful.ustrip(Unitful.C, Unitful.q) * Cᵍ)

"    UnitfulGauss.G
\nThe Newtonian gravitational constant, converted from `Unitful.G` to cm^3 / (g s^2).
\nDimension: 𝐋^3 𝐌^-1 𝐓^-2.
\nSee also: `Unitful.G`, `Unitful.cm`, `Unitful.g`, `Unitful.s`."
const G = Unitful.uconvert(cm^3 / g / s^2, Unitful.G)
"    UnitfulGauss.gn
\nThe standard acceleration of gravity, converted from `Unitful.gn` to cm / s^2.
\nDimension: 𝐋 𝐓^-2.
\nSee also: `Unitful.gn`, `Unitful.cm`, `Unitful.s`."
const gn = Unitful.uconvert(cm / s^2, Unitful.gn)
"    UnitfulGauss.h
\nPlanck's constant, converted from `Unitful.h` to erg s.
\nDimension: 𝐋^2 𝐌 𝐓^-1.
\nSee also: `Unitful.h`, `Unitful.erg`, `Unitful.s`."
const h = Unitful.uconvert(erg * s, Unitful.h)
"    UnitfulGauss.ħ
\nThe reduced Planck constant, converted from `Unitful.ħ` to erg s.
\nDimension: 𝐋^2 𝐌 𝐓^-1.
\nSee also: `Unitful.ħ`, `Unitful.erg`, `Unitful.s`."
const ħ = Unitful.uconvert(erg * s, Unitful.ħ)
"    UnitfulGauss.Φ0
\nThe superconducting magnetic flux quantum, represented in Gaussian webers.
\nDimension: sqrt(𝐌 𝐋^3) 𝐓^-1.
\nSee also: `Unitful.Φ0`, [`UnitfulGauss.Wbᵍ`](@ref)."
const Φ0 = Unitful.ustrip(Unitful.Wb, Unitful.Φ0) * Wbᵍ
"    UnitfulGauss.me
\nThe electron rest mass, converted from `Unitful.me` to grams.
\nDimension: 𝐌.
\nSee also: `Unitful.me`, `Unitful.g`."
const me = Unitful.uconvert(g, Unitful.me)
"    UnitfulGauss.mn
\nThe neutron rest mass, converted from `Unitful.mn` to grams.
\nDimension: 𝐌.
\nSee also: `Unitful.mn`, `Unitful.g`."
const mn = Unitful.uconvert(g, Unitful.mn)
"    UnitfulGauss.mp
\nThe proton rest mass, converted from `Unitful.mp` to grams.
\nDimension: 𝐌.
\nSee also: `Unitful.mp`, `Unitful.g`."
const mp = Unitful.uconvert(g, Unitful.mp)
"    UnitfulGauss.μB
\nThe Bohr magneton, represented in erg / Gaussᵍ.
\nDimension: sqrt(𝐌 𝐋^5) 𝐓^-1.
\nSee also: `Unitful.μB`, `Unitful.erg`, [`UnitfulGauss.Gaussᵍ`](@ref)."
const μB = Unitful.ustrip(erg / Unitful.Gauss, Unitful.μB) * erg / Gaussᵍ
"    UnitfulGauss.Na
\nAvogadro's constant, re-exported from `Unitful.Na`.
\nDimension: 𝐍^-1.
\nSee also: `Unitful.Na`."
const Na = Unitful.Na
"    UnitfulGauss.k
\nThe Boltzmann constant, converted from `Unitful.k` to erg / K.
\nDimension: 𝐋^2 𝐌 𝚯^-1 𝐓^-2.
\nSee also: `Unitful.k`, `Unitful.erg`, `Unitful.K`."
const k = Unitful.uconvert(erg / K, Unitful.k)
"    UnitfulGauss.R
\nThe molar gas constant, converted from `Unitful.R` to erg / (K mol).
\nDimension: 𝐋^2 𝐌 𝐍^-1 𝚯^-1 𝐓^-2.
\nSee also: `Unitful.R`, `Unitful.erg`, `Unitful.K`, `Unitful.mol`."
const R = Unitful.uconvert(erg / K / mol, Unitful.R)
"    UnitfulGauss.σ
\nThe Stefan-Boltzmann constant, converted from `Unitful.σ` to
erg / (cm^2 s K^4).
\nDimension: 𝐌 𝚯^-4 𝐓^-3.
\nSee also: `Unitful.σ`, `Unitful.erg`, `Unitful.cm`, `Unitful.s`, `Unitful.K`."
const σ = Unitful.uconvert(erg / cm^2 / s / K^4, Unitful.σ)
"    UnitfulGauss.R∞
\nThe Rydberg constant, converted from `Unitful.R∞` to cm^-1.
\nDimension: 𝐋^-1.
\nSee also: `Unitful.R∞`, `Unitful.cm`."
const R∞ = Unitful.uconvert(inv(cm), Unitful.R∞)

end # module UnitfulGauss
