# harvestConstraints_BC 0.0.3

* THLB and green-up now read `yieldTablesCumulative` only up to `thlbAge` (`tablesToAge()`), so
  longer tables from Biomass_yieldTables do not change them. The module stops if the tables end
  before `thlbAge`. No change while the tables stop at `thlbAge`.
