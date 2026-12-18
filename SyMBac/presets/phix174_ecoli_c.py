"""E. coli C in Luisa's mother machine, imaged at 40x Ph2, with phiX174 infection rounding (fitted 17 Dec 2026).

Use::

    from SyMBac.presets import phix174_ecoli_c as P

    sim = Simulation(sim_length=120, save_dir=..., **P.simulation_kwargs())
    sim.run_simulation(show_window=False)
    sim.draw_simulation_OPL(label_masks=True, cell_shape=P.cell_shape(infected_fraction=0.5))
    renderer = Renderer(simulation=sim, PSF=P.psf(), real_image=real_crop)
    image, mask = renderer.render_synthetic(scene_no=-1, **P.RENDER)

Where the numbers come from (``outputs/optics_match`` and ``docs/custom_geometry_notes.md``):
- Optics: Nikon 40x Ph2, NA 0.95 air, 0.108 µm/px; lens fit 16 Dec (cell profile).
- Cells 1.2 µm wide, up to 2.4 µm long, in a 1.5 µm trench: dark cell body 1.86 x 1.00 µm vs real
  1.83 x 1.04 µm (``cell_width_check.py``). The 0.3 µm cell-to-wall gap lets cells tilt (42% over 20 degrees vs
  24% real, from only 21 real cells). Joints x100 stiffer (no crushed cells).
- Device levels: fitted to real brightness ratios (``level_fit.py``): the wide channel beside the slot is drawn
  close to the PDMS level, as in the real images.
- Healthy cells: ends rounded (``HEALTHY_ROUNDNESS`` 0.3; 0.6 looked too oval).
- Infection rounding: PLACEHOLDER numbers. Real infected trenches (5-7 h) show both swollen round dark cells and
  pale lysed 'ghosts'; a threshold measure could not size the round cells (crowded, rare): hand-outline ~20-30.
"""
import zlib

PIX_MIC_CONV = 0.108
RESIZE_AMOUNT = 3
TRENCH_WIDTH_UM = 1.5
TRENCH_LENGTH_UM = 32.0  # real trenches are ~65-70 µm; 32 µm covers the mouth region and renders faster
CELL_WIDTH_UM = 1.2
CELL_MAX_LENGTH_UM = 2.4
JOINT_STIFFNESS_FACTOR = 100  # x SyMBac's default pivot-joint stiffness: stops cells crushing in the trench

PSF_KWARGS = dict(radius=50, wavelength=0.6, NA=0.95, n=1.0, apo_sigma=8.85, mode="phase contrast",
                  condenser="Ph2", resize_amount=RESIZE_AMOUNT, pix_mic_conv=PIX_MIC_CONV)

# Levels fitted to real brightness ratios (level_fit.py, 17 Dec): difference 0.030 vs 1.4-5.1 for the hand fit.
RENDER = dict(media_multiplier=150.0, device_multiplier=100.0, cell_multiplier=2.5, sigma=8.85, noise_var=0.0005,
              defocus=1.5, halo_top_intensity=0.8, halo_bottom_intensity=1.0, halo_start=0.6, halo_end=1.0,
              main_channel_um=40.0, outer_channel_um=3.0, outer_channel_level=0.1, device_blur_um=0.3,
              match_histogram=False, match_fourier=False, match_noise=False)

HEALTHY_ROUNDNESS = 0.3
# Infection (placeholders): over ROUNDING_FRAMES after infection a cell goes from the healthy shape to this one.
INFECTED_SHAPE = dict(roundness=1.0, width_scale=1.35, length_scale=0.75)
ROUNDING_FRAMES = 30  # 1 h at 2 min per frame
INFECTION_FRAMES = (60, 120)  # infections start between these frames


def simulation_kwargs():
    """Keyword arguments for ``SyMBac.simulation.Simulation`` (add ``sim_length`` and ``save_dir``)."""
    from SyMBac.physics.microfluidic_geometry import TrenchGeometrySpec
    scale = RESIZE_AMOUNT / PIX_MIC_CONV
    radius = CELL_WIDTH_UM * scale / 2
    return dict(trench_length=TRENCH_LENGTH_UM, trench_width=TRENCH_WIDTH_UM, cell_width=CELL_WIDTH_UM,
                cell_max_length=CELL_MAX_LENGTH_UM, max_length_std=0.3, width_std=0.05, pix_mic_conv=PIX_MIC_CONV,
                resize_amount=RESIZE_AMOUNT, gravity=0, phys_iters=15, lysis_p=0.0,
                geometry=TrenchGeometrySpec(width=TRENCH_WIDTH_UM * scale, trench_length=TRENCH_LENGTH_UM * scale),
                cell_config_overrides={"PIVOT_JOINT_STIFFNESS": 5_000 * (radius / 10) * JOINT_STIFFNESS_FACTOR})


def psf():
    """The fitted phase-contrast PSF, calculated."""
    from SyMBac.PSF import PSF_generator
    p = PSF_generator(**PSF_KWARGS)
    p.calculate_PSF()
    return p


def infection_frame(cell_id, infected_fraction, seed=0):
    """Frame at which a cell is infected, or None. Fixed per cell ID (and seed), so a cell keeps its fate."""
    u = (zlib.crc32(f"{seed}:{cell_id}".encode()) % 1_000_003) / 1_000_003
    if u >= infected_fraction:
        return None
    lo, hi = INFECTION_FRAMES
    return lo + (u / infected_fraction) * (hi - lo)


def cell_shape(infected_fraction=0.0, seed=0):
    """A ``cell_shape`` function for ``Simulation.draw_simulation_OPL``: rounded ends for every cell, and
    for infected cells a gradual change to ``INFECTED_SHAPE`` over ``ROUNDING_FRAMES`` after infection."""
    def shape(snapshot):
        start = infection_frame(snapshot.ID, infected_fraction, seed)
        if start is None or snapshot.t < start:
            return dict(roundness=HEALTHY_ROUNDNESS)
        f = min(1.0, (snapshot.t - start) / ROUNDING_FRAMES)
        return dict(roundness=HEALTHY_ROUNDNESS + f * (INFECTED_SHAPE["roundness"] - HEALTHY_ROUNDNESS),
                    width_scale=1 + f * (INFECTED_SHAPE["width_scale"] - 1),
                    length_scale=1 + f * (INFECTED_SHAPE["length_scale"] - 1))
    return shape
