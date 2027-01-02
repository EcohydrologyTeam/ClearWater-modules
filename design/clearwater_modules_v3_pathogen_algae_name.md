# Algae concentration read by the Pathogen process

`Pathogen` needs the floating algae concentration (ug-Chla/L) for light extinction. It reads `algae_floating`, the name that `FloatingAlgae` and `Riverine` register. If that name is absent it reads `ap`. If both are absent it uses 0 and logs one warning.
