# Official documentation consulted — 2026-10-18

The [WaveMetrics Smooth command reference](https://docs.wavemetrics.com/igorpro/commands/smooth) describes binomial smoothing as the default, in-place operation, and says Igor 6 and later switch to a multipass box method for factors at least 50. A root global can select the original binomial branch. It also defines the recorded even-width box convention and default endpoint handling. The consulted page does not specify the exact multipass width/pass sequence at factor 60.

The [WaveMetrics signal-processing documentation](https://docs.wavemetrics.com/igorpro/analysis/signal-processing) describes the original binomial method and a data-independent impulse-response check. Neither a historical-runtime impulse response nor a saved explicit factor-60 multipass specification was found among the inspected experiment records. These documents justify testing the original branch; they do not justify inventing another kernel.

No more than one documented original-branch candidate was evaluated. No kernel widths/pass counts were searched or fitted.
