library(biomod2)
library(ecospat)
library(terra)
library(ggplot2)
library(dplyr)

set.seed(5315)
# =========================
# 2. DADOS
# =========================
occ <- read.csv("01_occs/05_final/pachycerianthus_delwynae.csv")

env <- rast(
  list.files(
    "02_vars/vif/pachycerianthus_schlenzae/",
    pattern = "\\.tif$",
    full.names = TRUE
  )
)

# ========================
# 3. OCORRÊNCIAS
# =========================
colnames(occ)[1:2] <- c("lon", "lat")
xy <- occ[, c("lon", "lat")]
resp <- rep(1, nrow(xy))

xy2 <- xy
xy2$lon <- ifelse(xy2$lon > 180, xy2$lon - 360, xy2$lon)

terra::extract(env, xy)
terra::extract(env, xy2)

# Formating dataset to modeling
myBiomodData <- biomod2::BIOMOD_FormatingData(
  resp.var = resp,
  expl.var = env,      
  resp.xy  = xy,
  resp.name = "schlenzae",
  PA.nb.rep = 1,
  PA.nb.absences = 100,
  PA.strategy = "random",
  filter.raster = TRUE
)

# Calibration of simple bivariate models
# --------------------------------------------------
my.ESM <- ecospat::ecospat.ESM.Modeling(
  data = myBiomodData,
  models = c('GLM', 'GBM', 'MAXNET'),
  NbRunEval = 2,
  DataSplit = 70,
  weighting.score = c("AUC"),
  parallel = FALSE
)

# colnames(myBiomodData@data.env.var)
#ncol(myBiomodData@data.env.var)
# str(myBiomodData@data.env.var)

# Ensemble models
# --------------------------------------------------
my.ESM_EF <- ecospat::ecospat.ESM.EnsembleModeling(
  my.ESM,
  weighting.score = c("SomersD"), 
  threshold = 0
)

### thresholds to produce binary maps
my.ESM_thresholds <- ecospat.ESM.threshold(my.ESM_EF)

### Evaluation of bivariate and ensemble models based on standard cross-validation
my.ESM_EF$ESM.evaluations
my.ESM_thresholds

### Evaluation of the ensemble models based on the pooling procedure 
my.ESM_evaluations <- ecospat.ESM.EnsembleEvaluation(ESM.modeling.output= my.ESM,
                                                     ESM.EnsembleModeling.output = my.ESM_EF,
                                                     metrics= c("AUC","MaxTSS"),
                                                     EachSmallModels = FALSE)
my.ESM_evaluations$ESM.evaluations

### PROJECTION
env_proj <- rast(
  list.files(
    "02_vars/vif/cerianthus_vogti/proj/",
    pattern = "\\.tif$",
    full.names = TRUE
  )
)

# Carregar e projetar o shapefile
meow <- terra::vect("c:/R/Marcela/Shapefiles/MEOW/meow_ecos.shp")
meow <- terra::project(meow, terra::crs(env))

# Criar pontos espaciais das suas ocorrências
pts <- terra::vect(xy, geom = c("lon", "lat"), crs = terra::crs(env))

# Identificar em quais Reinos os pontos caem
id <- terra::extract(meow, pts)
spp_realm <- unique(id$REALM)

# Mostrar no console para você conferir
print(spp_realm)

# Criar o shapefile apenas com os Reinos identificados (o polígono completo)
realm_study_zone <- meow[meow$REALM %in% spp_realm, ]

# Plotar para conferir: você verá o Reino inteiro colorido e seus pontos em cima
plot(realm_study_zone, "REALM", main = "Realm Study zone")
points(pts, col = "red", pch = 20)

# 3. Recortar e Mascarar as Variáveis para a Projeção
# --------------------------------------------------
# Isso cria o "mundo" onde o ESM vai tentar prever a presença da espécie
env_proj <- terra::crop(env_proj, realm_study_zone)
env_proj <- terra::mask(env_proj, realm_study_zone)
plot(env_proj)

my.ESM_proj_meow <- ecospat::ecospat.ESM.Projection(
  ESM.modeling.output = my.ESM,
  new.env = env_proj
)

# Projeção do Ensemble na área recortada
my.ESM_EFproj_meow <- ecospat::ecospat.ESM.EnsembleProjection(
  ESM.prediction.output = my.ESM_proj_meow,
  ESM.EnsembleModeling.output = my.ESM_EF
)

plot(my.ESM_EFproj_meow)

writeRaster(my.ESM_EFproj_meow,
            "04_projs/ESM/cerianthus_vogti_hs.tif",
            overwrite = TRUE)

### Binary Projection based on max TSS of calibrated ESMs into new space                                                
threshold <- my.ESM_thresholds$TSS.th * 1000

my.ESM_EFproj_current_binary <- my.ESM_EFproj_meow > threshold

plot(my.ESM_EFproj_current_binary)

writeRaster(my.ESM_EFproj_current_binary,
            "04_projs/ESM/cerianthus_vogti_pd.tif",
            overwrite = TRUE)

## get the variable contributions of ESMs
var_contrib <- ecospat.ESM.VarContrib(my.ESM,my.ESM_EF)    
var_contrib

ef <- ecospat.ESM.VarContrib(my.ESM, my.ESM_EF)[,"EF"]

ef_perc <- (ef / sum(ef)) * 100
ef_perc

## get the response plots of ESMs
my.ESM_responsePlot <- ecospat.ESM.responsePlot(my.ESM_EF,my.ESM,fixed.var.metric = 'mean')
plot(my.ESM_responsePlot)

# =========================
# 2. Curvas de resposta
# =========================
my.ESM_responsePlot <- ecospat::ecospat.ESM.responsePlot(
  my.ESM_EF,
  my.ESM,
  fixed.var.metric = "mean"
)

# =========================
# 3. Transformar em dataframe
# =========================
df_list <- my.ESM_responsePlot

df <- do.call(rbind, lapply(names(df_list), function(var){
  data.frame(
    variable = var,
    x = df_list[[var]][,1],
    y = df_list[[var]][,2]
  )
}))

# =========================
# 4. CORRIGIR ESCALA (0–1)
# =========================
df$y <- df$y / 1000

# =========================
# 5. Renomear + unidades
# (ajuste se necessário)
# =========================
df$variable <- recode(df$variable,
                      "aspect" = "Aspect (°)",
                      #"bathy_mean" = "Bathymetry (m)",
                      #"o2_mean" = "Dissolved molecular oxygen (mmol . m⁻³)",
                      #"no3_mean" = "Nitrate (mmol . m⁻³)",
                      #"si_mean" = "Silicate (mmol . m⁻³)",
                      "slope" = "Slope (°)",
                      "so_mean" = "Salinity (PSU)",
                      "swd_mean" = "Current direction (°)",
                      "sws_mean" = "Current velocity (m·s⁻¹)",
                      #"thetao_mean" = "Temperature (°C)"
                      )

# =========================
# 6. Fonte Times New Roman
# =========================
windowsFonts(Times = windowsFont("Times New Roman"))

df$variable <- trimws(df$variable)

df$variable <- dplyr::recode(
  df$variable,
  "aspect" = "Aspect (°)",
  #"bathy_mean" = "Bathymetry (m)",
  #"o2_mean" = "Dissolved molecular oxygen (mmol . m⁻³)",
  #"no3_mean" = "Nitrate (mmol . m⁻³)",
  #"si_mean" = "Silicate (mmol . m⁻³)",
  "slope" = "Slope (°)",
  "so_mean" = "Salinity (PSU)",
  "swd_mean" = "Current direction (°)",
  "sws_mean" = "Current velocity (m·s⁻¹)",
  #"thetao_mean" = "Temperature (°C)"
)

# =========================
# 2. Gráfico com tudo junto
# =========================
p <- ggplot2::ggplot(df, aes(x = x, y = y, color = variable)) +
  geom_line(linewidth = 0.9, alpha = 0.9) +
  facet_wrap(~variable, scales = "free_x", ncol = 3) +
  scale_color_manual(values = c(
    "Aspect (°)" = "#0072B2",
    #"Nitrate (mmol . m⁻³)" = "#5a3a29",
    #"Silicate (mmol . m⁻³)" = "#000",
    #"Bathymetry (m)" = "#56B4E9",
   "Dissolved oxygen (mmol . m⁻³)" = "#f50000",
    "Slope (°)" = "#E69F00",
   "Salinity (PSU)" = "#009E73",
    "Current direction (°)" = "#CC79A7",
    "Current velocity (m·s⁻¹)" = "#D55E00"
    #"Temperature (°C)" = "#A020F0"
  )) +
  labs(
    x = "Environmental gradient",
    y = "Habitat suitability"
  ) +
  theme_minimal(base_size = 11, base_family = "Times") +
  theme(
    strip.text = element_text(face = "bold"),
    panel.grid = element_blank(),
    axis.line = element_line(),
    legend.position = "none"
  )

print(p)

# 💾 EXPORT
ggsave("000_images/ESM/response_curves/cerianthus_vogti.tiff", plot = p,
       dpi = 600, width = 18, height = 24,
       units = "cm", compression = "lzw")

ggsave("000_images/ESM/response_curves/cerianthus_vogti.jpg", plot = p,
       dpi = 300, width = 18, height = 24,
       units = "cm", quality = 100)
