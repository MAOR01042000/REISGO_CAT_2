# =============================================================================
# MODELO CATASTRÓFICO - INUNDACIÓN (OPCIÓN 1: CURVA DE MERCADO)
# Proyecto: Maestría en Ciencia de Riesgos - Riesgo Catastrófico
# =============================================================================

library(MASS)
library(dplyr)
library(ggplot2)
library(fitdistrplus)

# =============================================================================
# 0. PARÁMETROS GLOBALES
# =============================================================================

N_anios           <- 50          # Años de exposición
anio_inicio       <- 1975
anio_fin          <- 2025
idx_proyectado    <- 417         # Índice de precios proyectado
polizas_proy      <- 4990000     # Número de pólizas proyectado
n_eventos         <- 23          # Eventos observados
lambda            <- n_eventos / N_anios  # Frecuencia Poisson: 0.46 eventos/año

cat("=== PARÁMETROS DEL MODELO ===\n")
cat(sprintf("Período: %d - %d (%d años)\n", anio_inicio, anio_fin, N_anios))
cat(sprintf("Eventos observados: %d\n", n_eventos))
cat(sprintf("Frecuencia (lambda): %.4f eventos/año\n", lambda))
cat(sprintf("Índice de precios proyectado: %d\n", idx_proyectado))
cat(sprintf("Pólizas proyectadas: %s\n\n", format(polizas_proy, big.mark=",")))

# =============================================================================
# 1. CARGA DE DATOS
# =============================================================================

ruta <- "C:/Users/monis/OneDrive/Escritorio/ITAM/Maestría Ciencia de Riesgos/Trimestre 6/Riesgo Catastrófico/Clases_Athie/Proyecto/bases/"

perdidas  <- read.csv(paste0(ruta, "Perdidas_historicas_mercado.csv"),
                      encoding = "latin1", stringsAsFactors = FALSE)
exposicion <- read.csv(paste0(ruta, "expo_mercado_cliente.csv"),
                       encoding = "latin1", stringsAsFactors = FALSE)
capas      <- read.csv(paste0(ruta, "capas_reaseguro.csv"),
                       encoding = "latin1", stringsAsFactors = FALSE)

# Renombrar columnas para facilidad
colnames(perdidas)   <- c("n_perdida", "fecha", "perdida_usd", "perdida_res",
                           "perdida_com", "polizas", "indice_precio")
colnames(exposicion) <- c("zona", "expuesta", "mdo_res", "mdo_com",
                           "cli_res", "cli_com")
colnames(capas)      <- c("capa", "limite", "deducible")

# =============================================================================
# 2. NORMALIZACIÓN DE PÉRDIDAS (inflación + exposición)
# =============================================================================

perdidas <- perdidas %>%
  mutate(
    factor_inflacion  = idx_proyectado / indice_precio,
    factor_exposicion = polizas_proy   / polizas,
    factor_total      = factor_inflacion * factor_exposicion,
    perdida_norm      = perdida_usd * factor_total
  )

cat("=== PASO 1: PÉRDIDAS NORMALIZADAS ===\n")
print(perdidas %>% select(n_perdida, perdida_usd, factor_inflacion,
                           factor_exposicion, factor_total, perdida_norm))

cat(sprintf("\nMínimo:  $%s\n", format(round(min(perdidas$perdida_norm)),  big.mark=",")))
cat(sprintf("Máximo:  $%s\n", format(round(max(perdidas$perdida_norm)),  big.mark=",")))
cat(sprintf("Media:   $%s\n", format(round(mean(perdidas$perdida_norm)), big.mark=",")))
cat(sprintf("Mediana: $%s\n", format(round(median(perdidas$perdida_norm)), big.mark=",")))

# =============================================================================
# 3. MARKET SHARE DEL CLIENTE
# =============================================================================

# Solo zonas expuestas
exp_expuesta <- exposicion %>% filter(expuesta == 1)

mdo_total <- sum(exp_expuesta$mdo_res) + sum(exp_expuesta$mdo_com)
cli_total  <- sum(exp_expuesta$cli_res) + sum(exp_expuesta$cli_com)
market_share <- cli_total / mdo_total

cat(sprintf("\n=== MARKET SHARE DEL CLIENTE ===\n"))
cat(sprintf("Exposición mercado (zonas expuestas): $%s\n", format(round(mdo_total), big.mark=",")))
cat(sprintf("Exposición cliente (zonas expuestas): $%s\n", format(round(cli_total), big.mark=",")))
cat(sprintf("Market share global: %.4f (%.2f%%)\n\n", market_share, market_share*100))

# Market share por giro
ms_res <- sum(exp_expuesta$cli_res) / sum(exp_expuesta$mdo_res)
ms_com <- sum(exp_expuesta$cli_com) / sum(exp_expuesta$mdo_com)
cat(sprintf("Market share residencial: %.4f (%.2f%%)\n", ms_res, ms_res*100))
cat(sprintf("Market share comercial:   %.4f (%.2f%%)\n\n", ms_com, ms_com*100))

# =============================================================================
# 4. CURVA EP NO CONDICIONADA (MERCADO Y CLIENTE)
# =============================================================================

# Ordenar pérdidas normalizadas de mayor a menor
ep_mercado <- perdidas %>%
  arrange(desc(perdida_norm)) %>%
  mutate(
    rank       = row_number(),
    prob_exc   = rank / (N_anios + 1),      # probabilidad de excedencia anual (Weibull)
    periodo_retorno = 1 / prob_exc,
    perdida_cliente = perdida_norm * market_share
  )

cat("=== PASO 2: CURVA EP NO CONDICIONADA ===\n")
print(ep_mercado %>% select(n_perdida, perdida_norm, rank, prob_exc,
                             periodo_retorno, perdida_cliente))

# =============================================================================
# 5. AJUSTE DE DISTRIBUCIÓN DE SEVERIDAD (Lognormal)
# =============================================================================

x <- perdidas$perdida_norm

# Ajuste Lognormal
fit_ln <- fitdist(x, "lnorm")
mu_ln  <- fit_ln$estimate["meanlog"]
sg_ln  <- fit_ln$estimate["sdlog"]

# Ajuste Pareto (via MASS - fitdistr con Pareto generalizado)
# Usamos lognormal como distribución principal y Pareto como alternativa
# Para Pareto: fitear con método de momentos
xmin   <- min(x)
alpha  <- 1 + n_eventos / sum(log(x / xmin))   # MLE shape Pareto

cat("\n=== PASO 4: AJUSTE SEVERIDAD ===\n")
cat(sprintf("Lognormal: mu=%.4f, sigma=%.4f\n", mu_ln, sg_ln))
cat(sprintf("Pareto:    alpha=%.4f, xmin=$%s\n\n", alpha, format(round(xmin), big.mark=",")))

# Goodness of fit Lognormal
ks_ln <- ks.test(x, "plnorm", mu_ln, sg_ln)
cat(sprintf("KS test Lognormal: estadístico=%.4f, p-valor=%.4f\n", ks_ln$statistic, ks_ln$p.value))
cat("=> Usaremos Lognormal como distribución de severidad\n\n")

# =============================================================================
# 6. CURVA EP CONDICIONADA (frecuencia Poisson + severidad Lognormal)
# =============================================================================

# Simulación Monte Carlo para distribución de pérdida agregada anual
set.seed(42)
n_sim <- 100000

perdida_anual_sim <- replicate(n_sim, {
  n_ev <- rpois(1, lambda)
  if (n_ev == 0) return(0)
  sum(rlnorm(n_ev, mu_ln, sg_ln))
})

# Pérdida anual del cliente
perdida_cliente_sim <- perdida_anual_sim * market_share

cat("=== PASO 4: DISTRIBUCIÓN AGREGADA (Monte Carlo, n=100,000) ===\n")
cat(sprintf("Años simulados con 0 pérdidas: %.1f%%\n",
            mean(perdida_anual_sim == 0) * 100))
cat(sprintf("Media pérdida anual mercado:  $%s\n",
            format(round(mean(perdida_anual_sim)), big.mark=",")))
cat(sprintf("Media pérdida anual cliente:  $%s\n\n",
            format(round(mean(perdida_cliente_sim)), big.mark=",")))

# =============================================================================
# 7. MÉTRICAS: AAL, VaR, TVaR
# =============================================================================

# AAL / AEL
AAL_mercado <- mean(perdida_anual_sim)
AAL_cliente <- mean(perdida_cliente_sim)

# VaR
niveles <- c(0.95, 0.99, 0.995)
VaR_mercado <- quantile(perdida_anual_sim,  niveles)
VaR_cliente <- quantile(perdida_cliente_sim, niveles)

# TVaR (Expected Shortfall)
TVaR_mercado <- sapply(niveles, function(p) {
  mean(perdida_anual_sim[perdida_anual_sim > quantile(perdida_anual_sim, p)])
})
TVaR_cliente <- sapply(niveles, function(p) {
  mean(perdida_cliente_sim[perdida_cliente_sim > quantile(perdida_cliente_sim, p)])
})

cat("=== PASO 5: MÉTRICAS DE RIESGO ===\n")
cat(sprintf("AAL Mercado: $%s\n", format(round(AAL_mercado), big.mark=",")))
cat(sprintf("AAL Cliente: $%s\n\n", format(round(AAL_cliente), big.mark=",")))

metricas <- data.frame(
  Nivel    = c("95%", "99%", "99.5%"),
  VaR_Mdo  = round(VaR_mercado),
  VaR_Cli  = round(VaR_cliente),
  TVaR_Mdo = round(TVaR_mercado),
  TVaR_Cli = round(TVaR_cliente)
)
print(metricas)

# =============================================================================
# 8. PÉRDIDA ESPERADA EN CAPAS (reaseguro)
# =============================================================================

calc_perdida_capa <- function(perdidas_sim, deducible, limite) {
  pmin(pmax(perdidas_sim - deducible, 0), limite)
}

cat("\n=== PÉRDIDA ESPERADA EN CAPAS (cliente) ===\n")
for (i in 1:nrow(capas)) {
  ded   <- capas$deducible[i]
  lim   <- capas$limite[i]
  pe    <- mean(calc_perdida_capa(perdida_cliente_sim, ded, lim))
  cat(sprintf("Capa %d ($%s xs $%s): PE = $%s\n",
              i,
              format(lim, big.mark=","),
              format(ded, big.mark=","),
              format(round(pe), big.mark=",")))
}

# =============================================================================
# 9. CASOS DE USO
# =============================================================================

cat("\n=== PASO 6: CASOS DE USO ===\n")

# --- 9.1 Capital de Solvencia (VaR 95% - AAL) ---
VaR95_cli   <- quantile(perdida_cliente_sim, 0.95)
capital_sol <- VaR95_cli - AAL_cliente

cat(sprintf("\n[Capital de Solvencia]\n"))
cat(sprintf("VaR 95%% cliente:  $%s\n", format(round(VaR95_cli),   big.mark=",")))
cat(sprintf("AAL cliente:      $%s\n", format(round(AAL_cliente),  big.mark=",")))
cat(sprintf("Capital solvencia: $%s\n", format(round(capital_sol), big.mark=",")))

# --- 9.2 Tarificación de Producto ---
# Prima pura = AAL
# Prima técnica = Prima pura / (1 - gastos - utilidad - costo capital)
gastos      <- 0.25   # supuesto: 25% gastos totales
utilidad    <- 0.05   # supuesto: 5% utilidad
costo_cap   <- 0.03   # supuesto: 3% costo de capital
loading     <- 1 - gastos - utilidad - costo_cap  # = 0.67

prima_pura    <- AAL_cliente
prima_tecnica <- prima_pura / loading

cat(sprintf("\n[Tarificación de Producto]\n"))
cat(sprintf("Prima pura (AAL):     $%s\n", format(round(prima_pura),    big.mark=",")))
cat(sprintf("Loading total:        %.0f%% (gastos %.0f%% + utilidad %.0f%% + cap %.0f%%)\n",
            (1-loading)*100, gastos*100, utilidad*100, costo_cap*100))
cat(sprintf("Prima técnica:        $%s\n", format(round(prima_tecnica), big.mark=",")))

# --- 9.3 Tarificación Reaseguro por Capa (RoL) ---
cat(sprintf("\n[Tarificación Reaseguro - Rate on Line]\n"))
cat(sprintf("%-8s %-15s %-15s %-15s %-10s\n",
            "Capa", "Deducible", "Límite", "PE Capa", "RoL"))
for (i in 1:nrow(capas)) {
  ded  <- capas$deducible[i]
  lim  <- capas$limite[i]
  pe   <- mean(calc_perdida_capa(perdida_cliente_sim, ded, lim))
  rol  <- pe / lim
  cat(sprintf("%-8d $%-14s $%-14s $%-14s %.4f (%.2f%%)\n",
              i,
              format(ded, big.mark=","),
              format(lim, big.mark=","),
              format(round(pe), big.mark=","),
              rol, rol*100))
}

# =============================================================================
# 10. GRÁFICAS
# =============================================================================

# --- Curva EP no condicionada (mercado) ---
p1 <- ggplot(ep_mercado, aes(x = prob_exc, y = perdida_norm / 1e6)) +
  geom_line(color = "#2C7BB6", size = 1.2) +
  geom_point(color = "#2C7BB6", size = 2.5) +
  scale_x_log10(labels = scales::percent_format()) +
  labs(
    title    = "Curva EP No Condicionada - Mercado",
    subtitle = "Pérdidas normalizadas por inflación y exposición",
    x        = "Probabilidad de Excedencia Anual (escala log)",
    y        = "Pérdida (USD millones)"
  ) +
  theme_minimal(base_size = 13)

# --- Curva EP condicionada (cliente, simulación MC) ---
probs_ep  <- seq(0.01, 0.999, by = 0.001)
ep_cond   <- data.frame(
  prob_exc = 1 - probs_ep,
  perdida  = quantile(perdida_cliente_sim, probs_ep) / 1e6
)

p2 <- ggplot(ep_cond, aes(x = prob_exc, y = perdida)) +
  geom_line(color = "#D7191C", size = 1.2) +
  scale_x_log10(labels = scales::percent_format()) +
  labs(
    title    = "Curva EP Condicionada - Cliente",
    subtitle = "Distribución agregada: Poisson(λ=0.46) × Lognormal | Monte Carlo n=100,000",
    x        = "Probabilidad de Excedencia Anual (escala log)",
    y        = "Pérdida (USD millones)"
  ) +
  theme_minimal(base_size = 13)

# --- Histograma pérdidas anuales simuladas (cliente) ---
p3 <- ggplot(data.frame(x = perdida_cliente_sim[perdida_cliente_sim > 0] / 1e6),
             aes(x = x)) +
  geom_histogram(bins = 60, fill = "#ABD9E9", color = "white") +
  geom_vline(xintercept = VaR_cliente / 1e6, color = c("#F46D43","#D73027","#A50026"),
             linetype = "dashed", size = 0.9) +
  annotate("text", x = VaR_cliente[1]/1e6, y = Inf, label = "VaR 95%",
           vjust = 2, hjust = -0.1, color = "#F46D43", size = 3.5) +
  annotate("text", x = VaR_cliente[2]/1e6, y = Inf, label = "VaR 99%",
           vjust = 4, hjust = -0.1, color = "#D73027", size = 3.5) +
  annotate("text", x = VaR_cliente[3]/1e6, y = Inf, label = "VaR 99.5%",
           vjust = 6, hjust = -0.1, color = "#A50026", size = 3.5) +
  labs(
    title = "Distribución de Pérdida Anual - Cliente (años con pérdida > 0)",
    x     = "Pérdida anual (USD millones)",
    y     = "Frecuencia simulada"
  ) +
  theme_minimal(base_size = 13)

# Guardar gráficas
ggsave("EP_no_condicionada_mercado.png", p1, width=9, height=6, dpi=150)
ggsave("EP_condicionada_cliente.png",    p2, width=9, height=6, dpi=150)
ggsave("histograma_perdida_cliente.png", p3, width=9, height=6, dpi=150)

cat("\n=== GRÁFICAS GUARDADAS EN DIRECTORIO DE TRABAJO ===\n")
cat("1. EP_no_condicionada_mercado.png\n")
cat("2. EP_condicionada_cliente.png\n")
cat("3. histograma_perdida_cliente.png\n")
cat("\n¡Modelo completo!\n")


# Versión mejorada de p3
limite_zoom <- quantile(perdida_cliente_sim, 0.995) / 1e6  # zoom al 99.5%

p3_mejorada <- ggplot(
  data.frame(x = perdida_cliente_sim[perdida_cliente_sim > 0] / 1e6),
  aes(x = x)) +
  geom_histogram(bins = 80, fill = "#ABD9E9", color = "white") +
  geom_vline(xintercept = VaR_cliente[1] / 1e6, color = "#F46D43",
             linetype = "dashed", linewidth = 0.9) +
  geom_vline(xintercept = VaR_cliente[2] / 1e6, color = "#D73027",
             linetype = "dashed", linewidth = 0.9) +
  geom_vline(xintercept = VaR_cliente[3] / 1e6, color = "#A50026",
             linetype = "dashed", linewidth = 0.9) +
  annotate("text", x = VaR_cliente[1]/1e6, y = Inf,
           label = sprintf("VaR 95%%\n$%.1fM", VaR_cliente[1]/1e6),
           vjust = 1.5, hjust = 1.1, color = "#F46D43", size = 3.5) +
  annotate("text", x = VaR_cliente[2]/1e6, y = Inf,
           label = sprintf("VaR 99%%\n$%.1fM", VaR_cliente[2]/1e6),
           vjust = 1.5, hjust = 1.1, color = "#D73027", size = 3.5) +
  annotate("text", x = VaR_cliente[3]/1e6, y = Inf,
           label = sprintf("VaR 99.5%%\n$%.1fM", VaR_cliente[3]/1e6),
           vjust = 1.5, hjust = 1.1, color = "#A50026", size = 3.5) +
  coord_cartesian(xlim = c(0, limite_zoom)) +
  labs(
    title    = "Distribución de Pérdida Anual - Cliente (años con pérdida > 0)",
    subtitle = sprintf("Zoom al percentil 99.5%% | Cola derecha truncada en $%.1fM", limite_zoom),
    x        = "Pérdida anual (USD millones)",
    y        = "Frecuencia simulada"
  ) +
  theme_minimal(base_size = 13)

ggsave("histograma_perdida_cliente_v2.png", p3_mejorada, width = 9, height = 6, dpi = 150)
