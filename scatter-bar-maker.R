library(ggplot2)
library(dplyr)

df <- data.frame(
  Category = rep(c("Control", "2DG"), each = 2),
  Value = c(0.792, 1.262, 1.054, 0.490)
)

df$Category <- factor(df$Category, levels = c("Control", "2DG"))

# Compute group means
df_summary <- df %>%
  group_by(Category) %>%
  summarise(Mean = mean(Value), .groups = "drop")

# Plot
ggplot() +
  geom_bar(data = df_summary, aes(x = Category, y = Mean), 
           stat = "identity", fill = "lightblue", width = 0.5) +
  geom_point(data = df, aes(x = Category, y = Value), size = 3, 
             position = position_jitter(width = 0.1),
             alpha = 0.5) +
  geom_text(data = df_summary, aes(x = Category, y = Mean, label = round(Mean, 2)),
            vjust = -0.5, size = 4, fontface = "bold") +
  theme_light() +
  labs(title = "TBX21/T-bet", 
       y = "Fold-change (2^-ΔΔCt)")

