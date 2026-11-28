
# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()


# Load libraries
library(ggplot2)
library(dplyr)
library(plotrix)

# 1. Read the data
df <- read.csv("../dataset/rda/expvar.data.simple.partial.csv")# here, I extracted the information from the expvar.data.simple.partial.csv dataset 

simple_vals  <- c(12, 10, 5, 10, 1, 11)   # Simple method
partial_vals <- c(5, 5, 7, 9, 0.9, 3)   # Partial method
env_labels   <- c("Bio3_T", "Bio4_T", "Bio8_T", "Bio9_T", "Bio17_P", "Bio19_P")


env_labels <- c(
  "Isothermality",
  "Temperature seasonality",
  "Mean temperature of wettest quarter",
  "Mean temperature of driest quarter",
  "Precipitation of driest quarter",
  "Precipitation of coldest quarter"
)



# --- Colors: all Simple = dark grey, all Partial = light grey ---
simple_col  <- rep("darkgrey", length(simple_vals))
partial_col <- rep("lightgrey", length(partial_vals))

# --- Butterfly / pyramid plot ---
par(mar=c(5,5,4,2)) # adjust margins
pyramid.plot(
  lx = simple_vals,      # left wing (Simple)
  rx = partial_vals,     # right wing (Partial)
  labels = env_labels,   # variable names in center
  main = "Variance Explained by Environmental Variables",
  lxcol = simple_col,
  rxcol = partial_col,
  gap = 0,               # gap between sides
  show.values = TRUE,
  top.labels = c("Simple", "Environmental Variable", "Partial")
)


# --- Save as PDF ---
pdf("../dataset/Fig5a.pdf", width = 10, height = 8)  # size in inches

# --- Butterfly / pyramid plot ---
par(mar=c(5,5,4,2)) # adjust margins
pyramid.plot(
  lx = simple_vals,      # left wing (Simple)
  rx = partial_vals,     # right wing (Partial)
  labels = env_labels,   # variable names in center
  main = "Variance Explained by Environmental Variables",
  lxcol = simple_col,
  rxcol = partial_col,
  gap = 0,               # gap between sides
  show.values = TRUE,
  top.labels = c("Simple", "Environmental Variable", "Partial")
)

dev.off()  # finish saving


#ggplot is better to visualize


library(ggplot2)
library(dplyr)
library(tidyr)

# Example data
df <- data.frame(
  env = c(
    "Isothermality",
    "Temperature seasonality",
    "Mean temperature of wettest quarter",
    "Mean temperature of driest quarter",
    "Precipitation of driest quarter",
    "Precipitation of coldest quarter"
  ),
  Simple = c(12, 10, 5, 10, 1, 11),
  Partial = c(5, 5, 7, 9, 0.9, 3)
)

# Preserve original order of env variables
df$env <- factor(df$env, levels = df$env)

# Convert to long format
df_long <- df %>%
  pivot_longer(cols = c(Simple, Partial), names_to = "Type", values_to = "Value") %>%
  mutate(Value = ifelse(Type == "Simple", -Value, Value))  # Simple negative for left side

# --- Plot with custom x-axis limits and breaks ---
p <- ggplot(df_long, aes(x = Value, y = env, fill = Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_x_continuous(
    limits = c(-12, 10),
    breaks = c(-12, -10, -8, -6, -4, -2, 0, 2, 4, 6, 8, 10),
    labels = c(12,10,8,6,4,2,0,2,4,6,8,10)  # show all positive numbers
  ) +
  scale_fill_manual(values = c("Simple" = "darkgrey", "Partial" = "lightgrey")) +
  labs(x = "Variance Explained (%)", y = "Environmental Variable",
       title = "Variance Explained by Environmental Variables") +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_text(size = 10),
        legend.position = "top")

print(p)

# --- Save PDF at 300 dpi ---
ggsave("../dataset/Fig5a_2.pdf", p, width = 10, height = 8, dpi = 300)
