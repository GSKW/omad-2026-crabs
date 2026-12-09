# Происхождение данных

`crabs.csv` содержит восемь исходных столбцов `crabs` из пакета R MASS
7.3-66 в исходном порядке. Значения построчно сверены с
`MASS/data/crabs.rda` из [дистрибутива CRAN](https://cran.r-project.org/package=MASS).
Столбец `index` сохраняет нумерацию внутри пары `(sp, sex)`.

- [Описание MASS::crabs](https://stat.ethz.ch/R-manual/R-devel/library/MASS/html/crabs.html).
- Campbell N. A., Mahon R. J. A Multivariate Study of Variation in Two Species of
  Rock Crab of the Genus *Leptograpsus*. *Australian Journal of Zoology*,
  1974, 22(4), 417–425. [DOI 10.1071/ZO9740417](https://doi.org/10.1071/ZO9740417).
- Venables W. N., Ripley B. D. *Modern Applied Statistics with S*.
  4-е изд. Springer, 2002.

В [`LICENCE.note`](https://github.com/cran/MASS/blob/7.3-66/LICENCE.note) составители MASS указывают, что, по их сведениям,
на файлы датасетов `MASS/data/*.rda` авторское право не распространяется.
Условия лицензирования программного кода пакета указаны в описании MASS
(GPL-2 или GPL-3). В репозиторий включена текстовая копия данных.

Экспорт при установленном MASS: `Rscript -e 'write.csv(MASS::crabs, "crabs.csv", row.names = FALSE)'`. Он сохраняет значения и порядок, текстовое представление может отличаться.

SHA-256 опубликованного CSV
`c112a5e147591d8e04f32dbf3f3e2be2eb74860119c6f6b5e33191ef84ee16aa`.
