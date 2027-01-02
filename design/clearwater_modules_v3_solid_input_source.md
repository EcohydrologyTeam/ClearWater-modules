# Suspended solids input

Suspended solids enter two calculations: light extinction in `FloatingAlgae`, `BenthicAlgae` and `Pathogen`, and phosphorus partitioning in `Phosphorus` and the two algae processes.

Each process reads the variable `Solid` (mg/L) from the registry when it is there, so a sediment model or a data source can supply a value per cell and time. When `Solid` is not registered, all four processes use the parameter `Solid` (default 1.0 mg/L). A value set on one of them applies to the others in the same model.

## Phosphorus partitioning

The dissolved fraction of total inorganic phosphorus is

```
fdp = 1 / (1 + kdpo4 * Solid * 1e-6)
```

with `kdpo4` in L/kg and `Solid` in mg/L; the factor 1e-6 converts mg/kg to a dimensionless ratio. Only the particulate part, `(1 - fdp) * TIP`, settles, and only the dissolved part is available to algae. The default `kdpo4` is 0.0 L/kg, which makes all inorganic phosphorus dissolved. Set `kdpo4` for a site where phosphorus sorbs to suspended solids.
