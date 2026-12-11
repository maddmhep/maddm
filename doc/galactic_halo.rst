.. _galactic-halo:

Shared Galactic halo
====================

Set ``rhoDM`` in ``maddm_card.dat`` to choose the local dark matter
density, shared by direct detection and the Milky Way signals (default
:math:`0.3\,\mathrm{GeV\,cm^{-3}}`). At fixed halo shape, recoil rates
scale linearly with density and Galactic annihilation signals
quadratically. The original density used to publish a reference is
metadata; it does not override the card. The published direct-detection
upper limits, given at :math:`0.3\,\mathrm{GeV\,cm^{-3}}`, are rescaled by
``0.3/rhoDM``; dwarf J factors retain their original halo assumptions.

The default velocity distribution is the Standard Halo Model (SHM), a
Galactic Maxwellian truncated at ``vescape = 544`` km/s, with scale
``vMP = 238`` km/s. ``vMP`` is the mode of the untruncated Maxwellian
speed distribution. ``halo_velocity_profile`` selects the Galactic
velocity distribution; it is shared, together with ``vMP``, ``vescape``
and the parameters of the profile below, by the RAPIDD recoil rates and
the Milky Way annihilation, which use the same velocity laws. RAPIDD
boosts the distribution to the laboratory frame (``vSun_*``, and
``vEarth_mod`` for the annual modulation); the annihilation uses the
relative velocity of two DM particles, where this boost cancels.

.. list-table::
   :header-rows: 1

   * - Profile
     - Galactic velocity distribution
   * - ``SHM``
     - Native Maxwellian with a hard escape cutoff.
   * - ``SHM_beta``
     - Subtract a constant from the Maxwellian below the cutoff and
       renormalize. ``halo_beta = 1`` is the default; 0 recovers SHM.
   * - ``Lisanti``
     - Smoothly suppressed high-speed tail, with ``halo_lisanti_k = 1.5``
       by default.
   * - ``SHM_wLMC``
     - Add a second boosted, truncated Maxwellian, configured by
       ``halo_lmc_fraction``, ``halo_lmc_vb``, ``halo_lmc_sigb``,
       ``halo_lmc_vcut`` and ``halo_lmc_cosb``.

Below the escape speed, the unnormalized radial phase-space factors for
``SHM_beta`` and ``Lisanti`` are

.. math::

   f_\beta[v] &\propto e^{-v^2/v_0^2}-\beta e^{-v_{\rm esc}^2/v_0^2}, \\
   f_{\rm Lisanti}[v] &\propto
   \left[e^{-v^2/[k v_0^2]}-e^{-v_{\rm esc}^2/[k v_0^2]}\right]^k.

Both vanish outside the escape sphere. For the LMC option, the local
fraction defaults to 0.006, the stream speed to 570 km/s, the Maxwellian
scale to 100 km/s and its cutoff to 200 km/s in the stream rest frame.
The cosine ``halo_lmc_cosb`` (default −0.71) is the angle between the
stream and the laboratory velocity; it enters only the recoil rates, since
the annihilation depends only on the stream speed.

The published direct-detection limits assume the halo of each
collaboration (the default SHM of LZ and XENONnT, except PICO-60). The ratios R of the
DM-nucleon and DM-electron verdicts (and the limits rescaled to the
model) compute the signal of the model with the halo of the card and
the signal of the reference model of each published limit with the halo
of the collaboration (in the reference-count tables of RAPIDD), so they
include the effect of a different halo.

For annihilation, MadDM draws two independent velocities
from the same Galactic distribution and integrates the cross section
times their relative speed:

.. math::

   \langle\sigma u\rangle_f =
     \int\mathrm{d}u\,p_{\rm rel}[u]\,\sigma_f[u]\,u,
   \qquad u=|\mathbf v_1-\mathbf v_2|.

By default, ``mw_shm_npts = 16`` evaluates this integral as a weighted
sum at 16 relative speeds, with weights that sum to one. The two
incoming particles have speed :math:`u/2` in their centre-of-mass
frame. Increase the number of points and check convergence near
thresholds or narrow resonances. The LMC mixture, with LMC fraction
:math:`\zeta` (``halo_lmc_fraction``), has SHM--SHM, SHM--LMC and
LMC--LMC pair weights :math:`[1-\zeta]^2`, :math:`2\zeta[1-\zeta]` and
:math:`\zeta^2`. The LMC bulk velocity contributes to the mixed pairs
but cancels in same-component pairs.

``SHM_wLMC`` is a model of the Solar neighbourhood. The annihilation
average applies the same LMC fraction to the whole Milky Way, while the
Milky Way signals are dominated by the inner Galaxy, where the LMC
fraction is expected to be smaller and the escape speed larger. For
rates that vary smoothly with the relative speed the LMC changes the
average by :math:`\mathcal O(\zeta)` (about 2% for a pure
:math:`p`-wave rate with the defaults); for rates set by the high-speed
tail, such as kinematically forbidden channels or resonances, use it only
as a sensitivity check. MadDM prints a warning when ``SHM_wLMC`` with a
nonzero fraction enters the annihilation average. The default
``mw_velocity_model = halo`` enables distribution averaging for all
the profiles above; ``fixed`` is the legacy single-speed option for
the annihilation (the profile then enters only the recoil rates). Indirect detection computes the velocity integral
without requiring an installed RAPIDD library. Dwarf analyses retain
their separate velocity and J-factor inputs.

Indirect detection runs record the choice in ``Halo_velocity.json``
and, when detailed outputs are retained, write the Galactic
relative-speed rule (``MW_relative_speed.dat``). A local velocity law is used for the
Galactic calculations; it does not model radial velocity evolution
or recompute cosmic-ray transport.
