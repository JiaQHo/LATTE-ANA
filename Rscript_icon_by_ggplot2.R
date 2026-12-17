# setwd("")
getwd()
dir()


library(stringr)
library(ggplot2)
library(tidyr)
library(dplyr)
library(data.table)
library(patchwork)
library(ggrepel)
library(purrr)

custom_color= c("#6b4992", "#c75c8a", "#e89b9b", "#f1c3a2", "#f6e6b1","#a4c2db","#1b5b7e")
custom_color = c("#3951a2","#72aacf","#AABDBE","#E3D0AE","#fdb96b","#ec5d3b","#a80326")

library(scales)





# 生成数据
x <- seq(-2*pi, 2*pi, length.out = 1000)
df_sin <- data.frame(x = x, y = sin(x))
df_cos <- data.frame(x = x, y = cos(x))
head(df_sin)
head(df_cos)
df_sin[200,]
df_cos[200,]


# 创建sin曲线可视化
ggplot(df_sin, aes(x = x, y = y)) +
  geom_line(color = "#3951a2", size = 2.25) +
  geom_line(df_cos, mapping=aes(x = x-pi/2, y = y), color = "#3951a2", size = 2.25) +
  # annotate("segment", x=-4.723395561,  y=-1, yend=1, color = "#3951a2", linewidth=3) +
  annotate("segment", x=df_sin$x[150],  y=df_sin$y[150], yend=-df_sin$y[150], color = "#3951a2", linewidth=1.25) +
  
  annotate("segment", x=df_sin$x[200],  y=df_sin$y[200], yend=-df_sin$y[200], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[250],  y=df_sin$y[250], yend=-df_sin$y[250], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[300],  y=df_sin$y[300], yend=-df_sin$y[300], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[350],  y=df_sin$y[350], yend=-df_sin$y[350], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[400],  y=df_sin$y[400], yend=-df_sin$y[400], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[450],  y=df_sin$y[450], yend=-df_sin$y[450], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[500],  y=df_sin$y[500], yend=-df_sin$y[500], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[550],  y=df_sin$y[550], yend=-df_sin$y[550], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[600],  y=df_sin$y[600], yend=-df_sin$y[600], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[650],  y=df_sin$y[650], yend=-df_sin$y[650], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[700],  y=df_sin$y[700], yend=-df_sin$y[700], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[750],  y=df_sin$y[750], yend=-df_sin$y[750], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[800],  y=df_sin$y[800], yend=-df_sin$y[800], color = "#3951a2", linewidth=1.25) +
  annotate("segment", x=df_sin$x[850],  y=df_sin$y[850], yend=-df_sin$y[850], color = "#3951a2", linewidth=1.25) +
  
  # geom_point(mapping=aes(x=pi/2, y=1.15), shape=25, fill="#a80326", color="white", size=5) +
  theme_void() +
  xlim(c(-5,5))


ggsave("gene.png",units = "cm", width = 12, height = 6)
ggsave("gene.pdf",units = "cm", width = 8, height = 2.7)





# ---------- 参数 ----------
r <- 1                      # 半圆半径
cx <- 0; cy <- 0            # 半圆圆心
rc <- 0.5               # 圆的半径（放在三角形内部）
cxc <- 0; cyc <- 0.0   # 圆心位置

# ---------- 上半圆 ----------
theta <- seq(0, pi, length.out = 200)
semi <- data.frame(
  x = cx + r * cos(theta),
  y = cy + r * sin(theta),
  group = "semicircle"
)

# ---------- 下方等边三角形 ----------
# 底边两端点在半圆直径的两端，向下延伸成等边三角形
side <- 2 * r                        # 底边长 = 直径
h <- sqrt(3) / 2 * side              # 等边三角形高
tri <- data.frame(
  x = c(cx - r, cx + r, cx),
  y = c(cy, cy, cy - h),
  group = "triangle"
)
# ---------- 圆形 ----------
theta_c <- seq(0, 2 * pi, length.out = 300)
circ <- data.frame(
  x = cxc + rc * cos(theta_c),
  y = cyc + rc * sin(theta_c),
  group = "circle"
)

# ---------- 合并并绘图 ----------
df <- rbind(semi, tri)

ggplot(df, aes(x, y)) +
  # 半圆：用 polygon 闭合（从右端经上方到左端）
  geom_polygon(
    data = semi,
    aes(group = group),
    fill = NA, color = "#AABDBE", linewidth = 1.5
  ) +
  # 等边三角形
  geom_polygon(
    data = tri,
    aes(group = group),
    fill = NA, color = "#AABDBE", linewidth = 1.25
  ) +
  annotate("segment", x=-0.9, xend=0.9, y=0, linewidth=2, color="white") +
  coord_fixed(ratio = 1) +              
  # 圆
  # geom_point(mapping = aes(x=1,y=1), size=10, shape=21, color = "#AABDBE") +
  geom_polygon(
    data = circ,
    mapping = aes(x = x, y = y, group = group),
    fill = NA, color = "#AABDBE", linewidth = 1.5
  ) +
  theme_void() 

ggsave("loci.png",units = "cm", width = 5, height = 10)
ggsave("loci.pdf",units = "cm", width = 5, height = 10)








library(ggplot2)

# ---------- 参数 ----------
cx <- 0; cy <- 0          # 圆心
r  <- 1                   # 圆半径
n  <- 12                  # 射线数量
r_in  <- r * 1.         # 射线起点（略大于圆半径）
r_out <- r * 1.1          # 射线终点
lw <- 4                 # 射线线宽

# ---------- 圆 ----------
theta <- seq(0, 2 * pi, length.out = 300)
circle <- data.frame(
  x = cx + r * cos(theta),
  y = cy + r * sin(theta)
)

# ---------- 等距射线 ----------
angles <- seq(0, 2 * pi, length.out = n + 1)[-(n + 1)]  # 去掉重复的 2π
rays <- data.frame(
  x    = cx + r_in  * cos(angles),
  y    = cy + r_in  * sin(angles),
  xend = cx + r_out * cos(angles),
  yend = cy + r_out * sin(angles)
)

# ---------- 绘图 ----------
ggplot() +
  geom_polygon(
    data = circle,
    mapping = aes(x = x, y = y),
    fill = NA, color = "#6b4992", linewidth = 4
  ) +
  geom_segment(
    data = rays,
    mapping = aes(x = x, y = y, xend = xend, yend = yend),
    color = "#6b4992", linewidth = lw, lineend = "round"
  ) +
  geom_point(mapping = aes(x=-0.3,y=0.25), color="#6b4992", size=50) +
  geom_point(mapping = aes(x=-0.55,y=-0.5), color="#6b4992", size=5) +
  geom_point(mapping = aes(x=0.1,y=-0.6), color="#6b4992", size=20) +
  geom_point(mapping = aes(x=-0,y=0.8), color="#6b4992", size=5) +
  geom_point(mapping = aes(x=-0,y=0.8), color="#6b4992", size=5) +
  geom_point(mapping = aes(x=0.35,y=0.5), color="#6b4992", size=5) +
  # geom_point(mapping = aes(x=0.25,y=0.5), color="#6b4992", size=5) +
  geom_point(mapping = aes(x=0.55,y=0), color="#6b4992", size=20) +
  
  # geom_point(mapping = aes(x=-0.2,y=0.25), color="#6b4992", size=50) +
  
  coord_fixed(ratio = 1) +
  theme_void()


ggsave("virus.png",units = "cm", width = 10, height = 10)

ggsave("virus.pdf",units = "cm", width = 10, height = 10)






library(ggplot2)

# ---------- 参数 ----------
W  <- 2.0     # 漏斗顶部半宽
Y0 <- 1.5     # 漏斗顶部 y
Y1 <- 0.65    # 漏斗斜边收窄处的 y
Y2 <- 0.10    # 细颈底部（斜底）左端 y
Y3 <- -0.20   # 细颈底部右端 y
WN <- 0.28    # 细颈半宽（内部/中线）
LW <- 1.6     # 描边线宽

# ---------- 漏斗外轮廓点（顺时针，用于描边） ----------
# 注意：用中心线路径即可得到空心图标效果（fill = NA）
funnel_path <- data.frame(
  x = c(-W,  W,
        WN,  WN,
        WN, -WN,
        -WN, -WN,
        -W),
  y = c(Y0, Y0,
        Y1, Y2,
        Y3, Y2,
        Y3, Y1,
        Y0)
)

# ---------- 右侧三条横线 ----------
lines <- data.frame(
  x    = 0.85,
  xend = 2,
  y    = c(0.45, 0.25, 0.05),
  yend = c(0.45, 0.25, 0.05)
)

# ---------- 绘图 ----------
ggplot() +
  # 漏斗轮廓
  geom_polygon(
    data = funnel_path,
    mapping = aes(x = x, y = y),
    fill = NA,
    color = "#6b4992",
    linewidth = 3,
    linejoin = "round",   # 拐角圆润
    lineend  = "round"
  ) +
  # 右侧三条短线
  geom_segment(
    data = lines,
    mapping = aes(x = x, y = y, xend = xend, yend = yend),
    color = "#6b4992",
    linewidth = 3,
    lineend = "round"
  ) +
  # coord_fixed(ratio = 1) +
  annotate("segment", x=-0.28, y=-Inf, yend=Y2-0.05, linewidth=3, color="white") +
  # theme_classic()
  theme_void() 

ggsave("funnel.png",units = "cm", width = 8, height = 8)
ggsave("funnel.pdf",units = "cm", width = 8, height = 8)
