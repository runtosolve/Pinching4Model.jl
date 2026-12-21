# Pinching4Model

The OpenSees [`Pinching4`](https://opensees.berkeley.edu/wiki/index.php/Pinching4_Material) uniaxial material model in
Julia. Give it a displacement (or strain) history and the Pinching4 parameters, and it returns the force (or stress)
history: a pinched hysteretic response with a four-point envelope each way and damage to the unloading stiffness, the
reloading stiffness and the strength.

The functions follow the structure of the OpenSees material (`SetEnvelop`, `setTrialStrain`, `commitState`,
`getstate`, `updateDmg`, ...), so the code can be read side by side with the OpenSees source.

## Install

```julia
using Pkg
Pkg.add(url = "https://github.com/runtosolve/Pinching4Model.jl.git")
```

## Use

```julia
using Pinching4Model

d = [0.0:0.0001:0.006; 0.006:-0.0001:-0.006; -0.006:0.0001:0.0]     # displacement history

inputs = Pinching4Model.Inputs(
    d,
    "energy",                              # damage type, "energy" or "cycle"
    0.0001, 0.0055, 0.0188, 0.0189,        # strain1p to strain4p   (positive envelope)
    -0.0001, -0.0055, -0.0188, -0.0189,    # strain1n to strain4n   (negative envelope)
    2.0, 6.0, 7.0, 0.2,                    # stress1p to stress4p
    -2.0, -6.0, -7.0, -0.2,                # stress1n to stress4n
    0.5, 0.25, 0.05,                       # rDispP, rForceP, uForceP
    0.5, 0.25, 0.05,                       # rDispN, rForceN, uForceN
    1.0, 0.2, 0.3, 0.2, 0.9,               # gammaK1 to gammaK4, gammaKLimit   (unloading stiffness damage)
    0.5, 0.5, 2.0, 2.0, 0.5,               # gammaD1 to gammaD4, gammaDLimit   (reloading stiffness damage)
    1.0, 0.0, 1.0, 1.0, 0.9,               # gammaF1 to gammaF4, gammaFLimit   (strength damage)
    10.0)                                  # gE

force = Pinching4Model.response(inputs)    # one force for each displacement
```

The parameters have the meaning they have in the OpenSees command

```
uniaxialMaterial Pinching4 $matTag $ePf1 $ePd1 $ePf2 $ePd2 $ePf3 $ePd3 $ePf4 $ePd4 $eNf1 $eNd1 $eNf2 $eNd2 $eNf3 $eNd3 $eNf4 $eNd4
    $rDispP $rForceP $uForceP $rDispN $rForceN $uForceN $gK1 $gK2 $gK3 $gK4 $gKLim $gD1 $gD2 $gD3 $gD4 $gDLim
    $gF1 $gF2 $gF3 $gF4 $gFLim $gE $dmgType
```

but note the order of `Inputs`: the history and the damage type come first, and the envelope is given as the four
positive strains, the four negative strains, the four positive stresses and the four negative stresses, where OpenSees
alternates force and deformation.

## Verification against OpenSees

The response has been compared with the official OpenSees Pinching4 material (openseespy 3.8.0, a zero-length element
under displacement control) for three cases:

| Case | Damage type | Points | Largest force difference |
|---|---|---|---|
| OpenSees wiki example, cycled to its 12 peak points | energy | 15,821 | 5 × 10⁻¹² (peak force 4.7) |
| the same | cycle | 15,821 | 5 × 10⁻¹² (peak force 5.0) |
| envelope that softens after its second point, two cycles at each of 12 amplitudes past the peak | cycle | 34,881 | 5 × 10⁻¹² (peak force 5.5) |

The differences are the rounding of the reference files, which hold 12 significant digits. The reference responses
and the script that makes them are in the tests of [Pinching4ModelFit.jl](https://github.com/runtosolve/Pinching4ModelFit.jl),
which run this comparison.

`test/OpenSees_P4_example.jl` plots the response for the OpenSees wiki example (it needs CairoMakie).

## Fitting the parameters

[Pinching4ModelFit.jl](https://github.com/runtosolve/Pinching4ModelFit.jl) fits the parameters of this model to a
cyclic test or to the cyclic response of a finite element model.

## Reference

Lowes, L. N., Mitra, N., and Altoontash, A. (2004). *A beam-column joint model for simulating the earthquake response
of reinforced concrete frames.* PEER Report 2003/10, Pacific Earthquake Engineering Research Center, University of
California, Berkeley.
