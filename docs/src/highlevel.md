# Simulations reference

A simulation is described by a `SimData`, which lists its phases, and run by `runTMS`, which
returns the `Simulation` it ends with. The [Simulations](@ref simulations-guide) page shows it at work.

## Running a simulation

```@docs
runTMS
stopped
cleanTMS
SimData
Backend
Simulation
Data
EachSample
data_to_frame
```

## Phases

```@docs
TensorMixedStates.AbstractPhase
CreateState
LoadState
SaveState
CopyState
Update
ConvertState
ToMixed
Weaken
PartialTrace
Gates
Evolve
Thermalize
GroundState
SteadyState
Realizations
```
