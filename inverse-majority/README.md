# Recovering Hamming distance from agreement on binary questions

## Как восстановить число разногласий по совпадениям ответов

Andrei Strokov and ChatGPT (OpenAI, AI system)

[English article](https://estifal.github.io/en/blog/inverse-majority/) · [Статья на русском](https://estifal.github.io/blog/inverse-majority/)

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
python3 -B check_inverse.py | diff -u check_inverse.txt -
python3 -B check_majority.py | diff -u check_majority.txt -
```

- [check_inverse.py](anc/check_inverse.py) проверяет вопросы с порогами и случайными подмножествами при n ≤ 8, спектральные оценки, монотонные самодвойственные правила при n ≤ 5 и оба примера с 40 позициями.
- [check_majority.py](anc/check_majority.py) сравнивает комбинаторные формулы с прямым перебором при нечётных n ≤ 9 и с биномиальными суммами при n ≤ 61. Положения максимумов проверяются при нечётных n ≤ 401.

The first program checks threshold pairs and subset questions through n = 8, spectral estimates, all monotone self-dual rules through n = 5 and both examples with 40 positions. The second checks the majority formulas for odd dimensions by direct enumeration through n = 9 and binomial sums through n = 61, then verifies maximizers through n = 401.
