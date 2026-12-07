import numpy as np
import matplotlib.pyplot as plt
from enum import IntEnum
import os
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
import awkward as ak
import uproot


def plotAlignImpacts(
    labels,
    centralValues,
    sigmas,
    formatDicts,
    fname="align_impacts",
    scaleRot=True,
    title=None,
    xLim=None,
    extraText=None,
):
    """
    "Impacts plot" style comparison of the alignment corrections.

    Each row of the Y axis is a parameter (layer, coordinate).
    The X axis is the correction in mm,
    centred at zero.

    Parameters
    ----------
    labels: 1D array of parameter labels - defines the number nLabels of vertical entries
    centralValues: 2D array of shape (nSeries, nLabels) - central parameter values for each series
    sigmas: 2D array of shape (nSeries, nLabels) - parameter uncertainty values for each series
    formatDicts: 1D list of dicts, length nSeries - format and label settings for each series
    fname: file name to save the plot
    title: a title to plot
    xLim: an x-axis range limit

    Sign convention: the correction is drawn exactly as the fits return it.
    If truth is the INJECTED displacement, the expected correction is its
    opposite; pass -truth if you want to superimpose them.
    """
    nParams = len(labels)
    nSeries = len(formatDicts)
    assert centralValues.shape[0] == nSeries
    assert centralValues.shape[1] == nParams
    assert sigmas.shape[1] == nParams
    assert sigmas.shape[1] == nParams

    # inputs are in mm / radians - rescale to um / mrad here
    centralValues = centralValues * 1000.0
    sigmas = sigmas * 1000.0

    if scaleRot:
        # scale up rots for visualisation
        for ix in range(3, 6):
            for index in range(int(centralValues.shape[1] / 6)):
                centralValues[:, index * 6 + ix] *= 100
                sigmas[:, index * 6 + ix] *= 100
    # ---- figure: height proportional to the number of rows
    height = max(4.5, 0.34 * nParams + 1.4)
    fig, ax = plt.subplots(figsize=(7.5, height))

    # ---- zero line
    yPos = np.asarray(range(nParams), int) + 1
    ax.axvline(0.0, color="k", lw=1.1, zorder=2)
    offsetY = 0.3 / nSeries
    offsetSteps = nSeries - 1
    offsetStep = offsetSteps / 2
    for thing in range(nSeries):
        yPositions = yPos - offsetStep * offsetY
        means = centralValues[thing, :]
        errors = sigmas[thing, :]
        format = formatDicts[thing]
        hasErrs = np.count_nonzero(errors)
        if not hasErrs:
            ax.plot(means, yPositions, **format)
        else:
            ax.errorbar(means, yPositions, xerr=errors, **format)
        offsetStep -= 1

    # ---- axes
    ax.set_yticks(yPos)
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_ylim(yPos[-1] + 0.6, yPos[0] - 0.6)  # row 0 at the top
    ax.set_xlabel("Alignment correction [um / mrad]", fontsize=14)
    ax.grid(axis="x", ls=":", color="0.8", zorder=0)

    ax.set_ylabel(
        "Alignment parameter", fontsize=14
    )  # ---- horizontal separators between modules (every 6 parameters)
    for y in range(6, nParams, 6):
        ax.axhline(
            y + 0.5,
            color="0.5",
            linestyle="--",
            linewidth=0.8,
            alpha=0.4,
            zorder=1,
        )

    ax.set_axisbelow(True)

    if xLim is not None:
        ax.set_xlim(*xLim)

    if title:
        ax.set_title(title, fontsize=11)
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0.54, 1.001),
        ncol=2,
        frameon=False,
        fontsize=11,
        framealpha=0.95,
    )
    if extraText is not None:
        ax.text(
            0.00,
            1.01,
            "\n".join(extraText),
            transform=ax.transAxes,
            fontsize=11,
            ha="left",
            verticalalignment="bottom",
        )
    if scaleRot:
        ax.text(
            0.02,
            0.01,
            "Rotations magnified by\nfactor 100",
            transform=ax.transAxes,
            fontsize=10,
            ha="left",
            fontweight="bold",
            fontstyle="italic",
            verticalalignment="bottom",
        )
    fig.subplots_adjust(top=0.88)
    fig.savefig(str(fname) + ".png", dpi=150, bbox_inches="tight")
    fig.savefig(str(fname) + ".pdf", bbox_inches="tight")
    return fig, ax


# translate the Millepede-style 1-indexed doF
# labels to descriptive strings, following
# the (tx,ty,tz,rx,ry,rz) rigid body convention.
# the (-indexed) elements of fixedModules
# are assumed to be missing in the label list
# and will be accounted for (e.g. if 0 and 2 are
# marked as fixed,
# the assigned numbers in the labels will be 1,3,4,...
def telescopeDofLabels(numericalLabels, fixedModules=[]):
    alphaNumLabels = []

    moduleIds = []
    nOffset = 0
    for l in numericalLabels:
        theId = int((l - 1) / 6)
        if theId not in moduleIds:
            currentID = theId + nOffset
            if currentID in fixedModules:
                nOffset += 1
                currentID += 1
            moduleIds += [theId]
        subx = int((l - 1) % 6)
        pars = ["tx", "ty", "tz", "rx", "ry", "rz"]
        alphaNumLabels += [f"Module {currentID} {pars[subx]}"]
    return alphaNumLabels


# Read unbiased hit residuals (measurement - unbiased track prediction, in mm)
# from a RootTrackStatesWriter ntuple, for hits on the given geometry layer IDs.
def readUnbiasedHitResiduals(fname, geoLayers, tree="trackstates"):
    ntuple = uproot.open(fname)[tree].arrays(
        ["layer_id", "unbiased", "l_x_hit", "l_y_hit", "eLOC0_ubs", "eLOC1_ubs"]
    )
    # construct layer mask, to select all layers we wish to include
    layerMask = ntuple.layer_id == geoLayers[0]
    for l in geoLayers[1:]:
        layerMask = layerMask | (ntuple.layer_id == l)
    # add a requirement for an unbiased track fit to be stored
    selection = ntuple.unbiased & layerMask
    # now calculate the residuals for the selection we specified
    out = {}
    for coord, (meas, pred) in {
        "loc0": ("l_x_hit", "eLOC0_ubs"),
        "loc1": ("l_y_hit", "eLOC1_ubs"),
    }.items():
        r = ak.to_numpy(ak.flatten((ntuple[meas] - ntuple[pred])[selection])).astype(
            float
        )
        out[coord] = r[np.isfinite(r)]
    return out


# Superimpose the unbiased hit residual distributions of several
# trackstates ntuples (e.g. before / after alignment).
# files, formats: lists of equal length. Formats should at least include
# 'label' (for the legend), plus any desired formatting args.
# layers: telescope layer indices (0..nLayers-1)
# ranges: optional {"loc0": (lo, hi), "loc1": (lo, hi)} in um
def plotUnbiasedResiduals(
    files,
    formats,
    layers,
    fname="UnbiasedResiduals",
    nBins=100,
    ranges=None,
    extraText=None,
):
    assert len(files) == len(formats)
    layers = list(layers)
    geoLayers = [2 * l + 2 for l in layers]
    data = [readUnbiasedHitResiduals(str(f), geoLayers) for f in files]

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, coord in zip(axes, ["loc0", "loc1"]):
        samples = [d[coord] * 1.0e3 for d in data]  # mm -> um

        # x axis ranges
        if ranges is not None and coord in ranges:
            lo, hi = ranges[coord]
        else:
            ref = samples[0] if len(samples[0]) else np.concatenate(samples)
            half = np.percentile(np.abs(ref), 99) if len(ref) else 1.0
            lo, hi = -half, half

        bins = np.linspace(lo, hi, nBins + 1)

        # draw the contributions one by one
        for i, (r, fmt) in enumerate(zip(samples, formats)):
            # We require at least a legend label
            assert "label" in fmt.keys()
            # get mean and RMS for added printout
            mean = np.mean(r) if len(r) else np.nan
            rms = np.std(r) if len(r) else np.nan
            # draw the residuals for one scenario
            ax.hist(
                np.clip(r, lo, hi),  # fold over/underflow into edge bins
                bins=bins,
                # modify label on the fly to add mean/RMS
                **{k: v for k, v in fmt.items() if k != "label"},
                label=f"{fmt['label']}: $\\mu$ = {mean:.1f} um, RMS = {rms:.1f} um",
            )
        ax.axvline(0.0, color="0.5", lw=0.8, ls="--", zorder=0)
        ax.set_xlim(lo, hi)
        ax.set_xlabel(f"Unbiased residual {coord} (meas - track) [um]", fontsize=13)
        ax.set_ylabel("Hits / bin", fontsize=13)
        ax.grid(ls=":", color="0.8", zorder=0)
        ax.set_axisbelow(True)
        ax.legend(loc="upper left", frameon=False, fontsize=8.5)
        ax.set_ylim(0, ax.get_ylim()[1] * 1.3)
        ax.set_title(f"Telescope layers {layers}", fontsize=11, loc="right")
    if extraText is not None:
        fig.text(0.01, 1.0, "\n".join(extraText), fontsize=11, ha="left", va="bottom")
    fig.tight_layout()
    fig.savefig(str(fname) + ".png", dpi=150, bbox_inches="tight")
    fig.savefig(str(fname) + ".pdf", bbox_inches="tight")
    plt.close(fig)
    return data


if __name__ == "__main__":

    labels = np.array([1, 2, 3, 4], int)
    centralValues = np.zeros(dtype=float, shape=(3, len(labels)))
    sigmas = np.zeros(dtype=float, shape=(3, len(labels)))
    centralValues[0] = [-0.11, 0.1, 0.0, 0.09]
    centralValues[1] = [-0.12, 0.08, 0.0, 0.11]
    centralValues[2] = [-0.1, 0.1, 0.0, 0.1]
    sigmas[0] = [0.015, 0.015, 0.015, 0.015]
    sigmas[1] = [0.015, 0.015, 0.015, 0.015]
    formatDicts = [
        {"label": "Series 1", "fmt": "o", "color": "k", "markersize": 5},
        {"label": "Series 2", "fmt": "o", "color": "blue", "markersize": 5},
        {
            "label": "Truth",
            "marker": "s",
            "markeredgecolor": "#f31d1d",
            "markerfacecolor": "none",
            "linestyle": "none",
            "markersize": 11,
            "markeredgewidth": 1.6,
        },
    ]

    plotAlignImpacts(
        labels,
        centralValues,
        sigmas,
        formatDicts,
        fname="testImpacts",
        title=None,
        xLim=None,
    )
