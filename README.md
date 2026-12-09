# Морфометрия крабов · ОМАД 2026

Домашний проект по курсу «Основные методы анализа данных» НИУ ВШЭ.
По пяти измерениям описываем общий размер и пропорции тела, сравниваем разбиения
методом к-средних и оцениваем различия средних бутстрэпом.

В [MASS::crabs](https://stat.ethz.ch/R-manual/R-devel/library/MASS/html/crabs.html) 200 крабов из Фримантла, по 50 на каждую комбинацию пола и цветовой формы.
В [отчёте](report.pdf) приведены регрессия, МГК/SVD, метод к-средних, таблицы
сопряжённости и два способа построения бутстрэп-интервала. Источник и условия
распространения данных описаны [в каталоге данных](data/SOURCES.md).

- [analysis.py](analysis.py) выполняет все расчёты и записывает таблицы в `results/`, графики в `figures/`.
- [analysis.ipynb](analysis.ipynb) запускает тот же код и показывает результаты.
- [report/](report/) содержит редактируемый исходник PDF.

## Воспроизведение

Команды выполняются из каталога проекта. Проверено на Python 3.12.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python analysis.py
python -m nbconvert --to notebook --execute --inplace analysis.ipynb
```

В Windows PowerShell команда активации окружения — `.venv\Scripts\Activate.ps1`.

Для сборки PDF потребуется TeX Live с XeLaTeX, русской локализацией Babel и шрифтами
CM Unicode и Latin Modern Math из дистрибутива TeX Live. Сборка использует результаты расчёта.

```sh
cd report
python make_tables.py
latexmk -xelatex -interaction=nonstopmode -halt-on-error main.tex
cp main.pdf ../report.pdf
```

ФИО и группу для личной копии отчёта можно указать в `report/author.tex` перед сборкой.
Сведения об использовании Codex приведены в разделе «Описание применения генеративной модели» отчёта.
