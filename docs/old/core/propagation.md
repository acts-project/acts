(propagation_impl)=
# Propagation and extrapolation

The track propagation is an essential part of track reconstruction. This section describes the high-level classes and concepts used for this task in ACTS.

## Overview: Steppers and Navigators

The propagation through a geometry is based on the interaction of two different components:

* The **Stepper** provides the implementation of the solution of the equation of motion (either by analytical means or through numerical integration).
* The **Navigator** keeps track of the current position in the geometry and adjusts the step size so that the stepper does not step through a surface.

Following the general ACTS design, these classes do not manage their internal state via member variables, but provide an internal `State` struct which contains all relevant data and is managed by the propagator.

The interaction of these two components is handled by the {class}`Acts::Propagator` class template that takes the stepper and the navigator as template parameters:

```cpp
Propagator<Navigator, Stepper>
```

The propagator stops at the target surface, at the path limit (lowered by the loop protection), outside the volumes that the options allow, and at the end of the world. A propagation to a target surface outside the world needs `stopAtEndOfWorld = false`; with the stop on, it fails with `PropagatorError::TargetNotReached`. Any propagation with a target that stops elsewhere, for example at a volume constraint or at the path limit, fails the same way instead of returning parameters on a target it did not reach.

The result of a propagation holds the track parameters at the endpoint of the propagation, the transport Jacobian, the number of steps, the path length and the statistics.

## Running a propagation

The {class}`Acts::Propagator` is configured with {struct}`Acts::PropagatorOptions`. All available options can be found in {struct}`Acts::PropagatorPlainOptions`, from which {struct}`Acts::PropagatorOptions` inherits:

```cpp
Propagator::Options<> options(gctx, mctx);
options.stepping.maxStepSize = 100;
```

:::{tip}
The propagator also contains a loop-protection mechanism. It estimates a circle perimeter from the momentum and the magnetic field, and aborts the propagation when a certain fraction (default: 0.5) of the circle has been propagated. This behaviour can be changed in the {struct}`Acts::PropagatorOptions` via the boolean `loopProtection` and the float `loopFraction`.
:::

To propagate to the end, call `propagate(...)` with the initial track parameters, optionally a target surface, and the options. The result is an instance of {class}`Acts::Result`. It contains the actual result, or an error code in case something went wrong.

To act during the propagation, drive an {class}`Acts::Propagation` yourself. You own the loop, and the propagation holds the state. `advance()` performs one step, `advanceToNextSurface()` steps until a surface is reached. Both only return errors. Afterwards `stopReason()` says whether and why the propagation stopped, and `currentSurface()` is the surface it is on. A stop is found one call after the step that caused it, so you act on every surface first, including the target:

```cpp
Acts::Propagation propagation(propagator, options);
if (auto res = propagation.initialize(start, &target); !res.ok()) {
  return res.error();
}
// act on the start surface
while (!done) {
  if (auto res = propagation.advanceToNextSurface(); !res.ok()) {
    return res.error();
  }
  if (propagation.stopReason().has_value()) {
    break;
  }
  // act on *propagation.currentSurface()
}
auto result = propagation.finalize();
```

A caller can end the loop at any time, for example once it found all measurements. `stopReason()` is then empty. The first surface to act on is the reference surface of the start parameters, which you already have. Code that never stops the propagation, such as {struct}`Acts::MaterialInteractor`, can run as an observer with `run(observer)`. It calls the observer before the first step, after every step and after the stop.

The actor interface of earlier versions, with `act()` and `checkAbort()` hooked into `propagate(...)` through `Options<actor_t>`, still works. The composite {struct}`Acts::ActorList` is deprecated.

## Navigators

ACTS comes with a couple of different navigator implementations:
- The standard navigator {class}`Acts::Navigator` which performs the full navigation in the volume/layer/surface hierarchy
- The {class}`Acts::DirectNavigator` which takes a sequence of surfaces and just navigates to one after the other.
- The {class}`Acts::TryAllNavigator` which, as the name suggests, tries to intersect all available surfaces without acceleration structure and special assumptions. This navigator is meant for validation rather than production.
- The {class}`Acts::TryAllOverstepNavigator` which is similar to the {class}`Acts::TryAllNavigator`, but deliberately oversteps and then intersects surfaces which might have been missed by that step and targets them. This navigator is meant for validation rather than production.

The navigators provide information about the current position inside the geometry in their state variable (e.g. {struct}`Acts::Navigator::State` and {struct}`Acts::DirectNavigator::State`), e.g. pointers to the `currentSurface` and the `currentVolume`.

## Steppers

ACTS also provides a variety of stepper implementations. Since these in general can work very differently internally, the state itself is not the main interface to the steppers. Instead, all steppers provide a common API, to that we can pass instances of the stepper state. This allows a generic and template-based design even for very different steppers:

```cpp
template<typename propagator_state_t, typename stepper_t>
auto operator(propagator_state_t &state, const stepper_t &stepper) const {
  stepper.foo(state.stepping);
}
```

### AtlasStepper

The {class}`Acts::AtlasStepper` is a pure transcript from the ATLAS `RungeKuttaPropagator` and `RungeKuttaUtils`.

### StraightLineStepper

The {class}`Acts::StraightLineStepper` is a very stripped down stepper that just performs a linear propagation without magnetic field. It can be used for debugging, validation or other simple tasks.

### EigenStepper

The {class}`Acts::EigenStepper` implements the same functionality as the ATLAS stepper, however, the stepping code is rewritten by using `Eigen` primitives. Thus, it also uses a 4th-order Runge-Kutta algorithm for the integration of the EOM. Additionally, the {class}`Acts::EigenStepper` allows to customize the concrete integration step via **extension**.

The extension encapsulate the relevant equations for different environments. There exists a {struct}`Acts::EigenStepperDefaultExtension` that is suited for propagation in a vacuum, and the {struct}`Acts::EigenStepperDenseExtension`, that contains additional code to handle the propagation inside materials. Which extension is used is decided by the user.

The extension can be configured via the {class}`Acts::EigenStepper`:

```c++
using Stepper = Acts::EigenStepper<Acts::EigenStepperDenseExtension>;
```

By default, the {class}`Acts::EigenStepper` only uses the {struct}`Acts::EigenStepperDenseExtension`.

### MultiStepperLoop

The {class}`Acts::MultiStepperLoop` can extend any single-component stepper and is designed to internally handle a multi-component state, while interfacing as a single component to the navigator. It is mainly used for the {struct}`Acts::GaussianSumFitter`.
