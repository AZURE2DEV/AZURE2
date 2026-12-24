# channel_space_formal

The channel-space route in the formal basis for levels a few eV apart at an excitation energy of several MeV
(neutron resonances in the Reich-Moore form). `check.sh <AZURE2>` writes its model from
`tests/doppler_low_energy/models/trans.azr` (eight levels 2 eV apart in one J^pi group) and checks that the nodes are
solved in channel space, that the bilinear forms equal the level matrix's (`AZURE_CHANNEL_VERIFY`) and that the
outputs equal an `AZURE_LEVEL_SPACE=1` run.

It fails on a build where `solve_formal` applies the round-off test of e_k - E in the formal basis: there 72 % of the
nodes go to the level matrix as "near a pole" (21239 against 8271 channel-space solves; 4 against 29506 with the test
skipped).
