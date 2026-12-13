# EP07-E3B — experimental replay pilot

Status: controlled numerical integration pilot, not empirical validation.

Source: Paul Strachan, Twin Houses Experiment 1, University of Strathclyde, DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228, CC BY 4.0 as declared by publisher. Derived inputs from EP07-C/D1/D2/D3; original source unchanged.

## Method
Imports E3A Network and E2 airflow. Verifies manifests, input file hashes and exact interval alignment. Uses measured façade shortwave (nonnegative), D2 primary NFRC optical partition, measured west longwave and ambient ground proxy elsewhere, averaged east/west attic temperatures and measured cellar. Open/closed blind networks have identical dynamic state capacity and surface identity, so temperature and energy states are carried across blind transitions. Window reflection and optical residual are not added as heating. Physical duct default uses raw supply and UA=1/6 W/K; corrected option uses corrected supply and signed kitchen duct heat only, conditional on measured kitchen temperatures.

Heating-only proportional control P=clip(1000*(Tset-T),0,2000) W on six heated rooms; nameplate 2 kW from specification Fig. 7a, gain and selected capacity assumptions, not calibrated. Controller disabled when measured heater inputs supplied. 70/30 convection/radiation. Separate per-room heater and temperature integrals yield interval means, not endpoints masquerading as averages. Corridor heater zero. No observation CSV is opened.

## Reproduction
Use the command in the accompanying chat; default 50 hours, hourly original records, two cells/layer, both houses, BDF rtol 2e-7. --minutes 10 selects native ten-minute inputs. --hours 888 --start-hour 0 requests the full logged experiment, but full-length run and empirical mesh qualification are pending. --start-hour permits smoke testing later periods with uniform 20 C initial state; not a valid warm start or scored forecast. Final 96 hours deliberately excluded.

The result directory contains prediction CSVs and manifest. Surface mapping lists open-configuration surface metadata, and the closed configuration changes effective resistance/emissivity/absorptance where relevant. Energy ledger fields are signed interval kWh; temperature mean is integrated over interval. End temperatures use forcing from the interval just completed. Blind changes preserve dynamic states but massless surface temperature can jump.

## Development verification
50-hour continuous run passed both houses (100 hourly house intervals). Separate 2-hour smoke tests around hour 47 (blind transition), hour 215 (setpoint to ROLBS), and native 10-min corrected-duct replay around hour 47 passed. The two-hour hourly smoke test also passed with tenfold tighter relative tolerance. Analytical controller Jacobian checked by finite differences in active region. Max pilot integrated conservation residual 0.000155509 J. Detailed numbers and output hashes in reference JSON; floating-point outputs need not be byte-identical across platforms.

## Limitations
Coarse pilot mesh not empirically qualified; uniform 20 C initial fabric strongly affects heating. Controller not the measured hardware control, no capacity-setting or deadband calibration. E3A candidate geometry, thermal bridge omission, constant convection, simplified blind cavity/glazing, incomplete shortwave distribution, provisional N2 height and no infiltration pressure model persist. No empirical score or full 888-hour run asserted. Production solver and frozen 272-test baseline unchanged.
