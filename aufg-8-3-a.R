# Mathematik für Informatik 4: Übung 8
# Author: itsrye.dev
# Year: 2025

options(scipen=999)

zeichne3DPlot <- function(func, x0, y0){
  # Raster erzeugen
  x <- seq(x0-4, x0+4, length = 50)
  y <- seq(y0-4, y0+4, length = 50)
  z <- outer(x, y, Vectorize(func))  # outer berechnet f(x_i, y_j)
  
  # 3D-Plot
  persp(x, y, z, theta=30, phi=30, expand=0.5,
        col="lightblue", xlab="x", ylab="y", zlab="f(x,y)")
  title(sprintf("3D Plot von %s", deparse(substitute(func))))
}
zeichneKontourPlot <- function(func, x0, y0){
  # Raster erzeugen
  x <- seq(x0-4, x0+4, length = 50)
  y <- seq(y0-4, y0+4, length = 50)
  z <- outer(x, y, Vectorize(func))  # outer berechnet f(x_i, y_j)
  
  # Konturplot
  contour(x, y, z, nlevels=20, col="blue")
  title(sprintf("Konturplot von %s", deparse(substitute(func))))
}

# Zentrale Differenzenformel
zentrale_differnzenformel <- function(f, x0, h = 0.001) {
  (f(x0 + h) - f(x0 - h)) / (2 * h)
}
# Gradientenabstiegsverfahren mit 2 Variablen
nabla2 <- function(func, x, y, h) {
  dfdx <- (func(x + h, y) - func(x - h, y)) / (2*h)
  dfdy <- (func(x, y + h) - func(x, y - h)) / (2*h)
  return(list(dx = dfdx, dy = dfdy))
}

nabla <- function(func, x0, y0, h){
  c(
    function(y) {(func(x0+h, y) - func(x0-h,y))/(2*h)},
    function(x) {(func(x, y0+h) - func(x,y0-h))/(2*h)})
}

GradientenAbstieg <- function(func,
                              x0,
                              y0,
                              λ,
                              ε = 1e-06,
                              max_iter = 100,
                              r = 5
                              ) {
  x <- x0
  y <- y0
  λ_k <- λ
  for (k in 1:max_iter) {
    gvec <- nabla(func, x, y, λ_k*ε)
    gx <- nabla2(func, x, y, λ_k*ε)$dx
    gy <- nabla2(func, x, y, λ_k*ε)$dy
    cat(sprintf("---------\nk=%d\n---------\n", k))
    if (norm(gx, type = "2") < ε && norm(gy, type = "2") < ε) {
      x <- round(x, r)
      y <- round(y, r)
      cat(sprintf("Konvergiert innerhalb von %d Iterationen um x=%g und y=%g\n", k, x, y))
      return(c(x,y))
    }
    x_old <- x
    y_old <- y
    x <- x - λ_k * gx
    y <- y - λ_k * gy
    if (λ_k < 1e-10) {
      cat(
        sprintf(
          "Schrittweite λ_k zu klein.\nAbbruch mit λ_k=%g nach %d Iterationen\n",
          λ_k,
          k
        )
      )
      return(c(round(x,r),round(y,r)))
    } else if (λ_k > 1e10) {
      cat(
        sprintf(
          "Schrittweite λ_k zu groß\nAbbruch mit λ_k=%g nach %d Iterationen\n",
          λ_k,
          k
        )
      )
      return(c(round(x,r),round(y,r)))
    }
    if (x >= 1e+50 || y >= 1e+50){
      print("too big")
      return(c(round(x,r),round(y,r)))
    }
    cat(sprintf("x_%d=%g; x_%d=%g; λ_%d=%g\n", k - 1, x, k, x_old, k, λ_k))
    if (func(x, y) >= func(x_old, y_old)) {
      cat(sprintf("f(%g) >= f(%g)\n", x, x_old))
      λ_k <- λ_k / 2
    } else {
      cat(sprintf("f(%g) < f(%g)\n", x, x_old))
      λ_k <- λ_k * 1.1
    }
  }
  print(sprintf("Konvergiert nicht innerhalb von %d Iterationen\n", max_iter))
}

# Beispielfunktionen

fb1 <- function(x,y){
  x^2 + 3*y^2
}

GradientenAbstieg(fb1, 1, 1, 0.25)
zeichne3DPlot(fb1, 1,1)
zeichneKontourPlot(fb1, 1, 1)

fb2 <- function(x,y){
  x*y + x^3
}

GradientenAbstieg(fb2, 1, 1, 0.25)

fb3 <- function(x,y){
  sin(x)*cos(y)+x/y
}

GradientenAbstieg(fb3, 1, 1, 0.25)
zeichne3DPlot(fb3, 1,1)
zeichneKontourPlot(fb3, 1, 1)

# Aufgaben

f1 <- function(x,y){
  (x^2+y^2)*exp(-x)
}

GradientenAbstieg(f1, -1, 1, 0.25)
zeichne3DPlot(f1, -2,-2)
zeichneKontourPlot(f1, -2, -2)
