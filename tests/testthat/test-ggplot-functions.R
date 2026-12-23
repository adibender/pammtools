context("ggplot functions")

data("prothr", package = "mstate")
prothr <- prothr[1:200, ] |>
  filter(Tstart != Tstop) |>
  mutate(transition = as.factor(paste0(from, "->", to))) |>
  select(-trans)

ped_msm <- as_ped(
  data = prothr,
  formula = Surv(Tstart, Tstop, status) ~ .,
  transition = "transition",
  id = "id",
  timescale = "calendar"
)

pam_msm <- gam(
  ped_status ~ s(tend, by = transition, bs = "cr") + transition,
  data = ped_msm,
  family = poisson(),
  offset = offset
)

pam_msm_treat <- gam(
  ped_status ~ s(tend, by = transition, bs = "cr") + treat*transition,
  data = ped_msm,
  family = poisson(),
  offset = offset
)

ndf_msm <- make_newdata(ped_msm, 
  tend = unique(tend), 
  transition = unique(transition)) %>% 
  group_by(treat, transition) %>%
  add_trans_prob(pam_msm)

ndf_msm_treat <- make_newdata(ped_msm, 
  tend = unique(tend), 
  transition = unique(transition),
  treat = unique(treat)) %>% 
  group_by(treat, transition) %>%
  add_trans_prob(pam_msm_treat)

test_that("ggplot2 stairstep helper handles all directions", {
  stair_df <- data.frame(
    x = c(1, 3, 5),
    ymin = c(2, 4, 6),
    ymax = c(3, 5, 7)
  )

  stair_hv <- pammtools:::ggplot2_stairstep(stair_df, direction = "hv")
  stair_vh <- pammtools:::ggplot2_stairstep(stair_df, direction = "vh")
  stair_mid <- pammtools:::ggplot2_stairstep(stair_df, direction = "mid")
  stair_single <- pammtools:::ggplot2_stairstep(
    stair_df[1, , drop = FALSE],
    direction = "hv"
  )

  expect_equal(stair_hv$x, c(1, 3, 3, 5, 5))
  expect_equal(stair_vh$x, c(1, 1, 3, 3, 5))
  expect_equal(stair_mid$x, c(1, 2, 2, 4, 4, 5))
  expect_identical(nrow(stair_single), 0L)
})

polygon_bounds_at <- function(p, layer_idx, panel_idx, x0) {
  built <- ggplot2::ggplot_build(p)
  pp <- built$layout$panel_params[[panel_idx]]
  g <- ggplot2::layer_grob(p, layer_idx)[[panel_idx]]
  poly <- g$children[[1]]$children[[1]]
  px <- pp$x.range[1] + as.numeric(poly$x) * diff(pp$x.range)
  py <- pp$y.range[1] + as.numeric(poly$y) * diff(pp$y.range)
  m <- length(px)
  nxt <- c(2:m, 1L)
  t(vapply(x0, function(v) {
    hit <- which(
      pmin(px, px[nxt]) < v &
        pmax(px, px[nxt]) > v &
        abs(py - py[nxt]) < 1e-9
    )
    if (length(hit) == 0L) c(NA_real_, NA_real_) else range(py[hit])
  }, numeric(2)))
}

test_that("geom_stepribbon layer can be built", {
  ribbon_df <- data.frame(
    x = 1:4,
    ymin = c(0.1, 0.2, 0.3, 0.4),
    ymax = c(0.3, 0.4, 0.5, 0.6)
  )

  plt <- ggplot2::ggplot(
    ribbon_df,
    ggplot2::aes(x = x, ymin = ymin, ymax = ymax)
  ) +
    geom_stepribbon(direction = "hv")
  built <- ggplot2::ggplot_build(plt)
  grob <- ggplot2::ggplotGrob(plt)

  expect_identical(length(built$data), 1L)
  expect_true(all(c("x", "ymin", "ymax") %in% names(built$data[[1]])))
  expect_equal(built$data[[1]]$x, 1:4)
  expect_is(grob, "gtable")

  bounds_hv <- polygon_bounds_at(plt, 1L, 1L, c(0.5, 1.5, 2.5, 3.5))
  expect_equal(bounds_hv[, 1], c(NA_real_, 0.1, 0.2, 0.3), tolerance = 1e-6)
  expect_equal(bounds_hv[, 2], c(NA_real_, 0.3, 0.4, 0.5), tolerance = 1e-6)
})

test_that("geom_stepribbon aligns with pammtools intervals by default", {
  ped <- tumor[1:200, ] %>%
    as_ped(Surv(days, status) ~ ., cut = c(0, 500, 1000, 2000, 3000))
  model <- mgcv::gam(ped_status ~ s(tend, k = 4) + complications,
    data = ped, family = poisson(), offset = offset)
  ndf <- make_newdata(ped, tend = unique(tend),
    complications = levels(complications)) %>%
    add_hazard(model)

  p <- ggplot(ndf, aes(x = tend)) +
    geom_stephazard(aes(y = hazard, col = complications)) +
    geom_stepribbon(aes(ymin = ci_lower, ymax = ci_upper, fill = complications)) +
    facet_wrap(~ complications)

  expect_identical(p$layers[[2]]$geom_params$direction, "vh")
  rib <- layer_data(p, 2)
  est <- layer_data(p, 1)
  expect_equal(rib$x, est$x)

  mids <- c(250, 750, 1500, 2500)
  lvls <- sort(unique(ndf$complications))
  for (pnl in seq_along(lvls)) {
    truth <- ndf[ndf$complications == lvls[pnl], ]
    bounds <- polygon_bounds_at(p, 2L, pnl, mids)
    expect_equal(bounds[, 1], truth$ci_lower, tolerance = 1e-6)
    expect_equal(bounds[, 2], truth$ci_upper, tolerance = 1e-6)
  }
})

test_that("geom_stepribbon handles discrete x, direct layer(), and faceted stephazard", {
  disc_df <- data.frame(
    x = factor(c("a", "b", "c")),
    ymin = c(1, 2, 3),
    ymax = c(2, 3, 4)
  )
  p_disc <- ggplot2::ggplot(disc_df, ggplot2::aes(x = x, ymin = ymin, ymax = ymax)) +
    geom_stepribbon()
  expect_equal(as.numeric(ggplot2::layer_data(p_disc, 1)$x), c(1, 2, 3))

  num_df <- data.frame(
    x = c(1, 2, 3),
    ymin = c(0.1, 0.2, 0.3),
    ymax = c(0.4, 0.5, 0.6)
  )
  p_layer <- ggplot2::ggplot(num_df, ggplot2::aes(x = x, ymin = ymin, ymax = ymax)) +
    ggplot2::layer(
      geom = GeomStepribbon,
      stat = "identity",
      position = "identity"
    )
  expect_equal(ggplot2::layer_data(p_layer, 1)$x, c(0, 1, 2, 3))
  bounds_layer <- polygon_bounds_at(p_layer, 1L, 1L, c(0.5, 1.5, 2.5))
  expect_equal(bounds_layer[, 1], c(0.1, 0.2, 0.3), tolerance = 1e-6)
  expect_equal(bounds_layer[, 2], c(0.4, 0.5, 0.6), tolerance = 1e-6)

  facet_df <- expand.grid(tend = c(0.5, 1, 1.5), trt = c("a", "b"))
  facet_df$hazard <- seq_len(nrow(facet_df)) / 10
  p_fac <- ggplot2::ggplot(facet_df, ggplot2::aes(x = tend, y = hazard)) +
    geom_stephazard() +
    ggplot2::facet_wrap(~ trt)
  ld_fac <- ggplot2::layer_data(p_fac, 1)
  expect_equal(ld_fac$x[ld_fac$PANEL == "1"], c(0, 0.5, 1, 1.5))
  expect_equal(ld_fac$x[ld_fac$PANEL == "2"], c(0, 0.5, 1, 1.5))
})

test_that("gg_tensor uses tidy_smooth2d output grid consistently", {
  fit <- mgcv::gam(Sepal.Length ~ te(Sepal.Width, Petal.Length), data = iris)

  tidy_grid <- suppressWarnings(tidy_smooth2d(fit, ci = FALSE))
  tensor_plot <- gg_tensor(fit, ci = FALSE)

  expect_equal(nrow(tidy_grid), nrow(tensor_plot$data))
  expect_equal(tidy_grid$fit, tensor_plot$data$fit, tolerance = 1e-12)
})

test_that("gg_re does not mutate global ggplot theme", {
  fit <- mgcv::gam(Sepal.Length ~ s(Species, bs = "re"), data = iris)
  old_theme <- ggplot2::theme_get()

  gg_re(fit)

  expect_equal(ggplot2::theme_get(), old_theme)
})

test_that("tidy smooth confidence intervals use standard normal scaling", {
  z95 <- stats::qnorm(0.975)

  fit_1d <- mgcv::gam(Sepal.Length ~ s(Sepal.Width), data = iris)
  smooth_1d <- tidy_smooth(fit_1d, ci = TRUE)
  expect_equal(
    smooth_1d$ci_upper - smooth_1d$fit,
    z95 * smooth_1d$se,
    tolerance = 1e-10
  )

  fit_2d <- mgcv::gam(Sepal.Length ~ te(Sepal.Width, Petal.Length), data = iris)
  smooth_2d <- suppressWarnings(tidy_smooth2d(fit_2d, ci = TRUE))
  expect_equal(
    smooth_2d$ci_upper - smooth_2d$fit,
    z95 * smooth_2d$se,
    tolerance = 1e-10
  )
})

p_state_occupation = 
  gg_state_occupation(
    ndf_msm_treat, 
    group_var = "treat", 
    init_state = c(1,0,0)
  )

test_that("state occupation handles input correctly and returns ggplot object", {
  # 3-state model but init_state of length 4
  expect_error(
    gg_state_occupation(ndf_msm, init_state = c(1, 0, 0, 0))
  )
  p <- gg_state_occupation(ndf_msm, init_state = c(1, 0, 0))
  expect_s3_class(p, "ggplot")
  p_grouped <- gg_state_occupation(ndf_msm_treat, init_state = c(1, 0, 0), group_var = "treat")
  expect_s3_class(p_grouped, "ggplot")
})

test_that("state occupation plot has correct axis labels", {
  p <- gg_state_occupation(ndf_msm, init_state = c(1, 0, 0))
  expect_equal(p$labels$x, "Time")
  expect_equal(p$labels$y, "State occupation probability")
  expect_equal(p$labels$fill, "State")
})

test_that("state occupation applies facet wrap only when group_var is provided", {
  p <- gg_state_occupation(ndf_msm_treat, init_state = c(1, 0, 0), group_var = "treat")
  # Check that faceting is present
  expect_true(!is.null(p$facet))
  expect_false(inherits(p$facet, "FacetNull"))
  
  p <- gg_state_occupation(ndf_msm, init_state = c(1, 0, 0))
  expect_true(inherits(p$facet, "FacetNull"))
})

test_that("state occupation group labels from attributes are applied correctly", {
  p <- gg_state_occupation(ndf_msm_treat, init_state = c(1, 0, 0), group_var = "treat")
  # Factor levels should reflect the labels
  expect_true(is.factor(p$data[["treat"]]))
  expect_setequal(levels(p$data[["treat"]]), c("Placebo", "Prednisone"))
})


test_that("gg_slice honours the geom argument", {
  ped <- tumor[1:200, ] %>% as_ped(Surv(days, status) ~ .)
  model <- mgcv::gam(ped_status ~ s(tend) + s(age, by = complications),
    data = ped, family = poisson(), offset = offset)

  layers_of <- function(p) vapply(p$layers, function(l) class(l$geom)[1], "")

  p_line <- gg_slice(ped, model, "age", age = seq_range(age, 20),
    complications = levels(complications))
  expect_s3_class(p_line, "ggplot")
  expect_true("GeomRibbon" %in% layers_of(p_line))
  expect_true("GeomLine" %in% layers_of(p_line))

  p_point <- gg_slice(ped, model, "age", age = c(40, 60, 80),
    complications = levels(complications), geom = "point")
  expect_s3_class(p_point, "ggplot")
  expect_true("GeomErrorbar" %in% layers_of(p_point))
  expect_true("GeomPoint" %in% layers_of(p_point))
  expect_false("GeomRibbon" %in% layers_of(p_point))

  # without CI neither the ribbon nor the error bars are drawn
  p_point_noci <- gg_slice(ped, model, "age", age = c(40, 60, 80),
    complications = levels(complications), ci = FALSE, geom = "point")
  expect_false(any(c("GeomErrorbar", "GeomRibbon") %in% layers_of(p_point_noci)))

  expect_error(gg_slice(ped, model, "age", age = c(40, 60),
    complications = levels(complications), geom = "bar"), "should be one of")
})

test_that("gg_slice draws steps over the interval ending at each x", {
  ped <- tumor[1:200, ] %>%
    as_ped(Surv(days, status) ~ ., cut = c(0, 500, 1000, 2000, 3000))
  model <- mgcv::gam(ped_status ~ s(tend, k = 4) + complications,
    data = ped, family = poisson(), offset = offset)
  ndf <- make_newdata(ped, tend = unique(tend),
    complications = levels(complications)) %>%
    add_term(model, "tend")

  p <- gg_slice(ped, model, "tend", tend = unique(tend),
    complications = levels(complications), geom = "step")
  layers_of <- vapply(p$layers, function(l) class(l$geom)[1], "")
  expect_true(all(c("GeomStep", "GeomStepribbon") %in% layers_of))

  # value of the drawn stairs at x0, i.e. of the horizontal segment covering x0
  stair_at <- function(x, y, x0) {
    vapply(x0, function(v) {
      i <- which(x[-length(x)] <= v & x[-1] >= v & diff(y) == 0)[1]
      y[i]
    }, numeric(1))
  }
  mids <- c(250, 750, 1500, 2500)
  i_rib   <- which(layers_of == "GeomStepribbon")
  i_est   <- which(layers_of == "GeomStep")[1]
  rib     <- layer_data(p, i_rib)
  est     <- layer_data(p, i_est)
  dir_rib <- p$layers[[i_rib]]$geom_params$direction
  dir_est <- p$layers[[i_est]]$geom_params$direction
  for (g in unique(rib$group)) {
    truth <- ndf[ndf$complications == sort(unique(ndf$complications))[g], ]
    r <- rib[rib$group == g, ]
    # duplicated rows as in GeomStepribbon$draw_group()
    r <- pammtools:::ggplot2_stairstep(rbind(r, r)[order(c(r$x, r$x)), ],
      dir_rib)
    e <- ggplot2:::stairstep(est[est$group == g, ], dir_est)
    expect_equal(stair_at(r$x, r$ymin, mids), truth$ci_lower)
    expect_equal(stair_at(r$x, r$ymax, mids), truth$ci_upper)
    expect_equal(stair_at(e$x, e$y, mids), truth$fit)
  }
})
