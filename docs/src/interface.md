# Extension interface

The functions that phases, methods, destinations and states of one's own define or call, as
[Extending TMS](@ref) explains. They are experimental and not exported.

## Phases

```@docs
TensorMixedStates.prepare_phase
TensorMixedStates.run_phase
TensorMixedStates.step_done
TensorMixedStates.provided_values
```

## Methods

```@docs
TensorMixedStates.evolve_step
TensorMixedStates.prepared_evolver
TensorMixedStates.ket_evolver
TensorMixedStates.search
```

## Destinations

```@docs
TensorMixedStates.write_row
TensorMixedStates.check_list
TensorMixedStates.resume_mark
```

## States

```@docs
TensorMixedStates.representation
TensorMixedStates.as_backend
TensorMixedStates.as_representation
TensorMixedStates.ignored_options
TensorMixedStates.write_state
TensorMixedStates.read_state
TensorMixedStates.expect_value
TensorMixedStates.dense_bound
TensorMixedStates.project_on
TensorMixedStates.project_count
TensorMixedStates.exact_norm
TensorMixedStates.ket_applied
```
