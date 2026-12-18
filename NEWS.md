# harvestConstraints_BC 0.0.3

* THLB and green-up now read `yieldTablesCumulative` only up to `thlbAge` (`tablesToAge()`), so
  longer tables from Biomass_yieldTables do not change them. Tables that end before `thlbAge` stop
  at init, with a message naming
  Biomass_yieldTables' maxAge (timberSupply already stopped on them later). No change while the
  tables stop at `thlbAge`.
