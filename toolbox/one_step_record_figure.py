"""Display the native X and Y samples under true and directly perturbed chronologies."""

import matplotlib.pyplot as plt
import numpy as np

from toolbox.shape_input_figures import _handle, _keys, _read, _trim


def record_comparison(packages, data_dir, older, younger):
    records = packages.set_index("record", verify_integrity=True)
    if (set(records.index) != {"x", "y"} or records.history.nunique() != 1
            or records.target_rms_years.nunique() != 1 or not records["shape"].eq("C").all()):
        raise ValueError("The record example requires constant uncertainty in X and Y from the same run and level.")
    history = int(records.history.iloc[0])
    target = records.target_rms_years.iloc[0]
    signal = _read(data_dir / "generated" / f"h{history}_linear.csv")
    true_age = signal.age.to_numpy()

    draw_color = "#76A8C6"
    fig, axes = plt.subplots(2, 1, figsize=(12.2, 6.0), sharex=True)
    for ax, record in zip(axes, ["x", "y"]):
        entry = records.loc[record]
        with np.load(data_dir / entry.package_path, allow_pickle=False) as saved:
            if not np.array_equal(saved["age_true"], true_age):
                raise ValueError(f"The native sample ages for {record} differ from the chronology package.")
            draws = saved["ages"]
        if draws.shape != (int(entry.accepted_members), len(true_age)):
            raise ValueError(f"The stored draw count or sample count for {record} differs from the register.")
        if not (np.isfinite(draws).all() and (np.diff(draws, axis=1) < 0).all()
                and (draws[:, 0] >= older).all() and (draws[:, -1] <= younger).all()):
            raise ValueError(f"Accepted dates for {record} must preserve sample order and cover the analysis interval.")
        values = signal[record].to_numpy()
        # Draw the boundary margins too so a shifted segment still crosses each edge of the displayed interval.
        for assigned_age in draws:
            ax.plot(assigned_age, values, color=draw_color, lw=.9, alpha=.62, zorder=1)
        ax.plot(true_age, values, color="black", lw=.85, zorder=2)
        ax.set_ylabel(f"{record.upper()} (model units)")
        _trim(ax)
    axes[1].set_xlim(older, younger)
    axes[1].set_xticks(np.linspace(older, younger, 5))
    axes[1].set_xlabel("Age (kyr BP)")
    _keys(fig, [_handle("black", "True ages"), _handle(draw_color, "Chronology draws")], .98)
    fig.subplots_adjust(left=.08, right=.982, bottom=.10, top=.89, hspace=.19)

    accepted, requested = records.accepted_members, records.requested_members
    if (accepted == requested).all() and accepted.nunique() == 1:
        count = f"Each panel includes all {int(accepted.iloc[0])} chronology draws for that record."
    else:
        count = (f"X has {accepted.x} of {requested.x} requested draws available, "
                 f"and Y has {accepted.y} of {requested.y}.")
    summary = "Assigning new ages shifts the same X and Y observations horizontally along the time axis."
    caption = (f"Panel (a) shows X and panel (b) shows Y in run {history + 1} of the linear system, "
               f"from {older:g} to {younger:g} kyr BP. The black line connects the original sample values at "
               "their true ages. Each light blue line connects those same values at the ages assigned by one draw, "
               f"before interpolation onto the common grid. {count} X and Y receive independent draws with "
               f"the constant shape of uncertainty and a {target:g}-year RMS target per record. The curves "
               f"largely overlap because these shifts occupy a small part of the {(older-younger)*1000:,.0f}-year interval.")
    return "04_what_redating_does_to_a_record", fig, axes, summary, caption
