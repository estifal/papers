# Agreement without a common sufficient reason for monotone Boolean functions

## Согласие без общего достаточного основания для монотонных булевых функций

Andrei Strokov and ChatGPT (OpenAI, AI system)

[English article](https://estifal.github.io/en/blog/monotone-agreement/) · [Статья на русском](https://estifal.github.io/blog/monotone-agreement/)

## Сборка / Build

Для сборки [русского](ru.tex) и [английского](en.tex) текстов нужны TeX Live с поддержкой русского языка, pdfLaTeX, latexmk, tempora и newtx. Выполните команды в каталоге статьи.

Build the [English](en.tex) and [Russian](ru.tex) versions from this directory using TeX Live with Russian language support, pdfLaTeX, latexmk, tempora and newtx.

```sh
latexmk -pdf -halt-on-error ru.tex
latexmk -pdf -halt-on-error en.tex
```

## Проверка вычислений / Reproducing the calculations

Нужен Python 3.9 или новее. Используется только стандартная библиотека. Команды сравнивают вывод программ с сохранёнными результатами. При полном совпадении `diff` ничего не печатает.

Use Python 3.9 or later with the standard library. The commands compare the computed output with the supplied results. An empty diff indicates a match.

```sh
cd anc
python3 -B check_extrema.py | diff -u check_extrema.txt -
python3 -B check_models.py | diff -u check_models.txt -
```

- [check_extrema.py](anc/check_extrema.py) перебирает все монотонные правила при n ≤ 5 и проверяет разложение вероятности и линейные минимумы. При больших n сравниваются только выбранные правила.
- [check_models.py](anc/check_models.py) проверяет все случаи равенства при p = 1/2 для n ≤ 5 и сравнивает пары порогов при n = 512 и 1024.

The first program enumerates monotone rules through n = 5, checking the loss decomposition and the two linear minima. The second checks all equality cases at independence through n = 5 and compares the two candidate thresholds in each class at n = 512 and 1024. The large examples do not certify global optimality.
