# Releases

## $\pi$-PIC v1.3
- Added a [moving-window extension](EXTENSIONS.md).
- Added [absorbing boundaries](EXTENSIONS.md).
- Improved the handling of fields and particles in C++ extensions.
- Added `emc2`, an energy-conserving solver with improved momentum conservation.

## $\pi$-PIC v1.2
- Added options for the energy-correction routine in `ec` and `ec2` (see the [Python interface guide](guides/INTERFACES.md)).
- Added the [`focused_pulse` extension](EXTENSIONS.md) for initializing tightly focused pulses, such as dipole waves.

## $\pi$-PIC v1.1
- Added QED-PIC extensions for `qed_volokitin2023` and `qed_gonoskov2015` simulations ([details](EXTENSIONS.md)).
- Added the [`downsampler_gonoskov2022` extension](EXTENSIONS.md) for ensemble downsampling.
- Added the [`landau_lifshitz` extension](EXTENSIONS.md) for radiation reaction.
- Included minor corrections and improvements.

## $\pi$-PIC v1.0
- Added the `fourier_boris`, `ec`, and `ec2` solvers.
- Added `cellInterface` for extension development.
- Added Python interfaces.
