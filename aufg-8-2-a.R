# Mathematik für Informatik 4: Übung 8
# Author: itsrye.dev
# Year: 2025

# Zentrale Differenzenformel
zentrale_differnzenformel <- function(f, x0, h = 0.001) {
  (f(x0 + h) - f(x0 - h)) / (2 * h)
}
# Gradientenabstiegsverfahren
zeichnen <- function(func, xo, xun = (-abs(xo) * 2)-1, xob=(abs(xo) * 2)+1) {
  curve(
    func,
    xun ,
    xob,
    col = "blue",
    lwd = 2,
    ylim = c(-3, func(xob) + 2)
  )
  tangente <- function(x)
    func(xo) + func(xo) * (x - xo)
  curve(tangente,
        -2,
        2,
        col = "red",
        lty = 2,
        add = TRUE)
  points(xo,
         func(xo),
         pch = 19,
         col = "green",
         cex = 2)
}

GradientenAbstieg <- function(func,
                              nablafunc,
                              x0,
                              λ,
                              ε = 1e-04,
                              max_iter = 100) {
  x <- x0
  λ_k <- λ
  for (k in 1:max_iter) {
    cat(sprintf("---------\nk=%d\n---------\n", k))
    g <- nablafunc(x, λ_k*ε)
    if (norm(g, type = "2") < ε) {
      cat(sprintf("Konvergiert innerhalb von %d Iterationen um x=%g\n", k, x))
      zeichnen(func, x)
      return(x)
    }
    x_old <- x
    x <- x - λ_k * g
    if (λ_k < 1e-10) {
      cat(
        sprintf(
          "Schrittweite λ_k zu klein.\nAbbruch mit λ_k=%g nach %d Iterationen\n",
          λ_k,
          k
        )
      )
      zeichnen(func, x)
      return(x)
    } else if (λ_k > 1e10) {
      cat(
        sprintf(
          "Schrittweite λ_k zu groß\nAbbruch mit λ_k=%g nach %d Iterationen\n",
          λ_k,
          k
        )
      )
      zeichnen(func, x)
      return(x)
    }
    cat(sprintf("x_%d=%g; x_%d=%g; λ_%d=%g\n", k - 1, x, k, x_old, k, λ_k))
    if (func(x) <= func(x_old)) {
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

fb1 <- function(x)
  (x - 2)^2 + 1
fb1ab <- function(x, h) {
  zentrale_differnzenformel(fb1, x, h)
}
GradientenAbstieg(fb1,
                  nablafunc = fb1ab,
                  x0 = 2,
                  λ = 0.05)

fb2 <- function(x)
  sin(x) + 0.1 * x^2
fb2ab <- function(x, h) {
  zentrale_differnzenformel(fb2, x, h)
}
GradientenAbstieg(fb2,
                  nablafunc = fb2ab,
                  x0 = -1.5,
                  λ = 0.05)

fb3 <- function(x)
  x^2 - 2 * cos(x)
fb3ab <- function(x, h) {
  zentrale_differnzenformel(fb3, x, h)
}
GradientenAbstieg(fb3,
                  nablafunc = fb3ab,
                  x0 = -1.5,
                  λ = 0.05)

fb4 <- function(x) {
  x^3 - 6 * x + 5 * sin(x)
}
fb4ab <- function(x, h) {
  zentrale_differnzenformel(fb4, x, h)
}
GradientenAbstieg(fb4,
                  nablafunc = fb4ab,
                  x0 = 1,
                  λ = 0.05)

fb5 <- function(x) {
  exp(-0.1 * x) * sin(3 * x) - 0.5
}
fb5ab <- function(x, h) {
  zentrale_differnzenformel(fb5, x, h)
}
GradientenAbstieg(fb5,
                  nablafunc = fb5ab,
                  x0 = 1,
                  λ = 0.05)
GradientenAbstieg(fb5,
                  nablafunc = fb5ab,
                  x0 = 0,
                  λ = 0.05)
GradientenAbstieg(fb5,
                  nablafunc = fb5ab,
                  x0 = -2,
                  λ = 0.05)

# 1. Funktion: f(x) = x^2 - 2*cos(x)
# geformt aus: x^2 - 2*cos(x) = 0
(f1 <- function(x) {
  x^2 - 2 * cos(x)
})

f1ab <- function(x, h) {
  2 * x + 2 * sin(x)
}

f1abalt <- function(x, h) {
  zentrale_differnzenformel(f1, x, h)
}

# 2. Funktion f(x) = x + 2 - tan(x).
# umgeformt aus: tan(x) = x + 2
f2 <- function(x) {
  x + 2 - tan(x)
}

f2ab <- function(x, h) {
  zentrale_differnzenformel(f2, x, h)
}

# 3. Funktion f(x)=0.0005*x^6 - 0.01*x^5 + 0.12 * x^4 - 0.5 * x^3 + 0.75 *x^2 - 0.4*x
f3 <- function(x) {
  0.0005 * x^6 - 0.01 * x^5 + 0.12 * x^4 - 0.5 * x^3 + 0.75 * x^2 - 0.4 *
    x
}
f3ab <- function(x, h) {
  zentrale_differnzenformel(f3, x, h)
}

# Rechnen

# für f1
# mit der genauen Ableitung und x0 = 1.5
GradientenAbstieg(f1,
                  nablafunc = f1ab,
                  x0 = 1.5,
                  λ = 0.05)
# mit der genauen Ableitung und x0 = 1.25
GradientenAbstieg(f1,
                  nablafunc = f1ab,
                  x0 = 1.25,
                  λ = 0.25)
# mit der angenäherten Ableitung und x0 = 1.5
GradientenAbstieg(f1,
                  nablafunc = f1abalt,
                  x0 = 1.5,
                  λ = 0.1)
# mit der angenäherten Ableitung und x0 = 1.25
GradientenAbstieg(f1,
                  nablafunc = f1abalt,
                  x0 = 1.25,
                  λ = 0.25)
# mit der angenäherten Ableitung und x0 = -1.25
GradientenAbstieg(f1,
                  nablafunc = f1abalt,
                  x0 = -1.25,
                  λ = 0.25)

# für f2

# mit der angenäherten Ableitung und x0 = 1.25
GradientenAbstieg(f2,
                  nablafunc = f2ab,
                  x0 = 1.25,
                  λ = 0.5)

# für f3

GradientenAbstieg(f3,
                  nablafunc = f3ab,
                  x0 = 1.5,
                  λ = 0.5)
zeichnen(f3, 1)
GradientenAbstieg(f3,
                  nablafunc = f3ab,
                  x0 = 2,
                  λ = 0.5)
# wie in der Vorlesung:
GradientenAbstieg(f3,
                  nablafunc = f3ab,
                  x0 = 0,
                  λ = 5,ε=0.001 )

