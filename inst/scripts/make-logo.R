#' Code used to create the package logo (`man/figures/logo.png`).
#'
#' The PI3 emblem (without the text part) is cropped from the PI3 logo and
#' placed in a hexagon sticker with the package name below it, in JetBrains
#' Mono (downloaded from Google Fonts with showtext). Run from the package
#' root.

library(magick)
library(hexSticker)
library(showtext)

# Download the PI3 logo (WebP served as .jpg) and crop the emblem
url <- paste0(
    "https://images.squarespace-cdn.com/content/v1/67473ed3f7c40961aab1c2b8/",
    "4031bf36-5a26-4837-9582-246034dba9a9/PI3-logo-horz.jpg?format=1500w"
)
tmp <- tempfile(fileext = ".jpg")
download.file(url, tmp, mode = "wb")
emblem <- image_read(tmp) |>
    image_crop("380x460+705+115") |>
    image_trim() |>
    image_transparent("white", fuzz = 10)
emblem_file <- tempfile(fileext = ".png")
image_write(emblem, emblem_file, format = "png")

# Font
font_add_google("JetBrains Mono", "jetbrains", regular.wt = 700)
showtext_auto()

pi3_blue <- "#1B75BC"
sticker(
    emblem_file,
    package = "pi3kit", p_size = 18, p_color = "black",
    p_family = "jetbrains", p_y = 0.56,
    s_x = 1, s_y = 1.2, s_width = 0.32, s_height = 0.32,
    h_fill = "white", h_color = pi3_blue, h_size = 1.8,
    url = "github.com/PolyploidyBII/pi3kit", u_size = 3, u_color = pi3_blue,
    u_family = "jetbrains", u_x = 0.99, u_y = 0.1,
    filename = "man/figures/logo.png", dpi = 300
)
