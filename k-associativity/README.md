# Андрей Строков и ChatGPT (OpenAI, система ИИ)

Andrei Strokov and ChatGPT (OpenAI, AI system)

## Размеры классов и концентрация равенств при k-ассоциативности
## Class sizes and the concentration of equivalent pairs under k-associativity

Сборка обеих версий в TeX Live с поддержкой русского языка.
Build both PDFs with TeX Live including Russian language support.

    latexmk -pdf paper-ru.tex
    latexmk -pdf paper.tex

Для воспроизведения таблиц и приложения выполните следующие команды.
Run these commands to reproduce the tables and the appendix.

    cd anc
    python3 verify.py --large
    python3 profiles.py

Сравните вывод с counts.txt и profiles.txt соответственно.
Compare the output with counts.txt and profiles.txt, respectively.
