test_that("default phase windows are ordered and scaled from the 2N value", {
  windows <- make_phase_windows(dna_2n_value = 900)
  expect_identical(windows$phase_label, c("G1", "Early S", "Mid S", "Late S", "G2/M"))
  expect_equal(windows$x_min[2:4], c(819, 1138.5, 1458))
  expect_equal(windows$x_max[2:4], c(1138.5, 1458, 1777.5))
  expect_equal(windows$x_min[[5]], 1507.5)
  expect_equal(windows$x_max[[5]], 1912.5)
  expect_error(validate_s_phase_bins(list(early = 1:2)), "early, mid, and late")
})

test_that("rectangular EdU gates separate low-signal and S-phase bands", {
  gates <- make_rectangular_phase_gates(dna_2n_value = 1000, y_limits = c(500, 80000))
  expect_equal(nrow(gates), 5)
  expect_equal(gates$ymax[c(1, 5)], c(2500, 2500))
  expect_equal(gates$ymin[2:4], rep(2500, 3))
})

test_that("events use half-open gate boundaries and retain unmatched events", {
  gates <- data.frame(gate = c("A", "B"), xmin = c(0, 1), xmax = c(1, 2), ymin = c(0, 0), ymax = c(2, 2))
  events <- data.frame(dna_norm = c(0, 0.999, 1, 2, NA), target_norm = rep(1, 5))
  assigned <- assign_events_to_gates(events, gates)
  expect_identical(as.character(assigned$gate), c("A", "A", "B", "ungated", "ungated"))
})

test_that("phase medians enforce the minimum event count", {
  windows <- data.frame(phase = c("early", "late"), phase_label = c("Early S", "Late S"),
                        x_min = c(0, 2), x_max = c(2, 4), phase_index = 1:2)
  dat <- data.frame(dna_norm = c(0.5, 1.5, 2.5), target_norm = c(10, 20, 100))
  result <- calculate_phase_signal_medians(dat, windows, minimum_events = 2)
  expect_equal(result$median_signal[[1]], 15)
  expect_true(is.na(result$median_signal[[2]]))
  expect_identical(result$n, c(2L, 1L))
})

test_that("replicate summaries and reference ratios are computed within groups", {
  dat <- data.frame(replicate_index = c(1, 1, 2, 2), condition = rep(c("Control", "Drug"), 2),
                    value = c(10, 20, 5, 15))
  ratio <- add_reference_ratio(dat, "value", "Control")
  expect_equal(ratio$ratio, c(1, 2, 1, 3))
  summary <- summarize_across_replicates(ratio, "ratio", "condition")
  drug <- summary[summary$condition == "Drug", ]
  expect_equal(drug$replicate_n, 2)
  expect_equal(drug$mean, 2.5)
  expect_error(add_reference_ratio(dat, "value", "Missing"), "not among the quantified samples")
})

test_that("technical acquisitions are averaged after quantitation", {
  values <- data.frame(
    replicate = rep(c("Bio 1", "Bio 2"), each = 4),
    replicate_index = rep(1:2, each = 4),
    technical_replicate = rep(c("T1", "T2"), 4),
    condition = rep(c("Control", "Control", "Drug", "Drug"), 2),
    condition_index = rep(c(1L, 1L, 2L, 2L), 2),
    median_signal = c(10, 14, 20, 24, 30, 34, 60, 64),
    n = rep(100L, 8)
  )
  averaged <- facspseudocolor:::average_technical_replicates(values, "median_signal")
  expect_equal(averaged$median_signal, c(12, 22, 32, 62))
  expect_equal(averaged$technical_n, rep(2L, 4))
  expect_equal(averaged$n, rep(200, 4))
})

# ---------------------------------------------------------------------------
# Numerical regression: phase-gate bands on the background-subtracted scale.
#
# Values are those measured on a real eight-acquisition EdU experiment
# (SansamLab/facspseudocolor#42). The panels plotted background-subtracted
# signal plus a display offset of 10,000 over 5,592-424,817. The legacy
# constant 2.5 * dna_2n_value = 2500 put the band split at 12,500 on that axis,
# below the median plotted value of the EdU-negative population (10,509 -- i.e.
# the "non-replicating" boxes started above half the negative cells) and far
# below the EdU-positive cells (95th percentile 200,000-338,000). The fitted
# per-acquisition boundary sat at 23,963 on the plotted axis
# (23,575-24,212 across acquisitions).
# ---------------------------------------------------------------------------

edu_band_fixture <- function(boundaries_bgsub,
                             pseudocolor_signal = "background_subtracted",
                             negative_y_range = NULL,
                             s_phase_y_range = NULL) {
  structure(
    list(
      config = list(
        plot_type = "edu",
        pseudocolor_signal = pseudocolor_signal,
        dna_2n_value = 1000,
        s_phase_bins = NULL,
        g1_x_range = NULL,
        g2m_x_range = NULL,
        negative_y_range = negative_y_range,
        s_phase_y_range = s_phase_y_range
      ),
      normalized_data = lapply(boundaries_bgsub, function(value) {
        list(data = data.frame(
          dna_norm = c(1000, 1500, 2000),
          target_bgsub = c(100, 20000, 30000),
          edu_boundary_bgsub = rep(value, 3)
        ))
      })
    ),
    class = "facs_analysis"
  )
}

test_that("background-subtracted EdU bands split at the fitted EdU boundary", {
  offset <- 10000
  display_limits <- c(5592, 424817)
  # 23,575 / 23,963 / 24,212 on the plotted axis.
  analysis <- edu_band_fixture(c(13575, 13963, 14212))

  gates <- facspseudocolor:::analysis_display_gate_rectangles(
    analysis, display_limits, offset
  )

  expect_equal(gates$gate, c("G1", "Early S", "Mid S", "Late S", "G2/M"))
  # G1 and G2/M: displayed floor up to the fitted boundary.
  expect_equal(gates$ymin[c(1, 5)], rep(5592, 2))
  expect_equal(gates$ymax[c(1, 5)], rep(23963, 2))
  # Early/Mid/Late S: fitted boundary up to the displayed ceiling.
  expect_equal(gates$ymin[2:4], rep(23963, 3))
  expect_equal(gates$ymax[2:4], rep(424817, 3))
  # The legacy constant would have put the split at 12,500 on this axis.
  expect_false(isTRUE(all.equal(gates$ymax[[1]], 12500)))
})

test_that("the legacy normalized path keeps the 2.5 * dna_2n_value split", {
  analysis <- edu_band_fixture(c(13575, 13963, 14212),
                               pseudocolor_signal = "normalized")
  gates <- facspseudocolor:::analysis_gate_rectangles(analysis, c(500, 80000))
  expect_equal(gates$ymax[c(1, 5)], rep(2500, 2))
  expect_equal(gates$ymin[2:4], rep(2500, 3))
})

test_that("explicitly configured bands override the fitted boundary", {
  analysis <- edu_band_fixture(
    c(13575, 13963, 14212),
    negative_y_range = c(500, 2500), s_phase_y_range = c(2500, 80000)
  )
  gates <- facspseudocolor:::analysis_gate_rectangles(analysis, c(500, 80000))
  expect_equal(gates$ymax[c(1, 5)], rep(2500, 2))
  expect_equal(gates$ymin[2:4], rep(2500, 3))
})

test_that("an unavailable or out-of-range fitted boundary falls back to legacy", {
  no_boundary <- edu_band_fixture(numeric(0))
  no_boundary$normalized_data <- list(
    list(data = data.frame(dna_norm = c(1000, 2000), target_bgsub = c(1, 2)))
  )
  expect_null(
    facspseudocolor:::analysis_edu_signal_threshold(no_boundary, c(500, 80000))
  )
  gates <- facspseudocolor:::analysis_gate_rectangles(no_boundary, c(500, 80000))
  expect_equal(gates$ymax[c(1, 5)], rep(2500, 2))

  outside <- edu_band_fixture(c(900000, 900000, 900000))
  expect_null(
    facspseudocolor:::analysis_edu_signal_threshold(outside, c(500, 80000))
  )
})

test_that("make_rectangular_phase_gates rejects an unusable signal threshold", {
  expect_error(
    make_rectangular_phase_gates(y_limits = c(500, 80000), signal_threshold = NA_real_),
    "one finite number"
  )
  expect_error(
    make_rectangular_phase_gates(y_limits = c(500, 80000), signal_threshold = 90000),
    "strictly inside"
  )
})
