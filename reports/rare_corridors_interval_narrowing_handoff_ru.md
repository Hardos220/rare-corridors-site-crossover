# Передача задачи: сужение строгого интервала для `p*` и `a*`

**Дата передачи:** 29 декабря 2026 г.  
**Рабочий каталог:** `C:\Cursor\Math_problems\percolation_k_uniform`  
**Главная цель:** получить строгий интервал ширины `0.1` или меньше для обеих
величин `p*` и `a*`. Интервал по `p*` уже удовлетворяет этому требованию.
Основной открытый вопрос — интервал по `a*`.

Этот файл предназначен для передачи другой нейросети вместе с репозиторием.
Все пути ниже указаны относительно корня репозитория, если не сказано иное.

---

## 1. Задача в одном абзаце

Нужно продолжить доказательные вычисления для узельной перколяции в
периодических мозаиках из треугольников и шестиугольников. Искомые константы
определяются равенством скоростей затухания

\[
  \tau_H(p^*)=\tau_T(1-p^*),\qquad
  a^*=\frac1{\tau_H(p^*)}.
\]

Здесь `H` — сотовая решётка, `T` — треугольная решётка на ветви matching graph.
Нужно усилить конечные, проверяемые оценки так, чтобы получить Level C
сертификат для плоскости с

```text
upper(a*) - lower(a*) <= 0.1
upper(p*) - lower(p*) <= 0.1.
```

Текущая лучшая принятая строгая оценка для `a*` имеет ширину около `0.55447`.
Требуемое улучшение — уменьшить её примерно в 5.55 раза.

---

## 2. Математическая модель

### 2.1. Геометрия

`T` — треугольная решётка с базисом

```text
e1 = (1, 0)
e2 = (1/2, sqrt(3)/2).
```

Удаление одного цветового класса правильной трёхцветной раскраски `T` даёт
сотовую решётку `H`. В координатах

```text
A = e1 + e2
B = -e1 + 2*e2
```

строятся квадратные острова и коридоры ширины `w`. При `w/log(n) -> a`
предельный переход определяется равенством `a*tau = 1`.

### 2.2. Узельная matching-ветвь

Для site percolation используется matching graph. Обычная planar dual
подстановка для ветви `T` запрещена. Треугольная решётка самосопряжена как
matching graph. Для `H` matching graph реализуется через соответствующее
периодическое представление с кликами.

Один примитивный продольный шаг `T` равен одной трети макроскопического
шага по координате `B`. Поэтому

```text
tau_T_macroscopic = 3 * tau_T_primitive,
rho_T_macroscopic = rho_T_primitive^3.
```

Фактор `3` должен сохраняться во всех новых скриптах, сертификатах и
интерпретациях. Потеря или повторное применение этого фактора даёт неверный
результат.

### 2.3. Функция crossover

```text
g(p) = tau_H(p) - tau_T(1-p).
```

Используемые математические предположения:

1. plane-rate certificates действительно дают заявленные односторонние
   границы для бесконечной плоскости;
2. `g(p)` непрерывна;
3. `g(p)` строго убывает;
4. ветвь `T` построена на site matching graph;
5. логарифм натуральный.

При этих предположениях строгие знаки `g(p_minus)>0` и `g(p_plus)<0`
дают `p*` внутри `[p_minus,p_plus]`.

---

## 3. Текущий статус и точные числа

### 3.1. Лучший принятый строгий сертификат

Основной рабочий результат:

```text
p* in (0.585053, 0.601971)
width(p*) = 0.016918

a* in (3.665644514600, 4.220116245781)
width(a*) = 0.554471731181
```

JSON:

```text
results/followup_a100/bk_v2/cover/precision_h595_t405_h15_t11.json
```

SHA-256 JSON, зафиксированный в отчёте:

```text
d4691cf31089317746f94437c7464c0e5716a8c840e567640e4ebc6c846ae84b
```

Сертификат:

```text
method: site-h595-t405-intersection-v1
verified: true
strict: true
evidence: plane bounds using saved independent integer reports
```

Это вычислительный Level C результат при перечисленных выше предположениях.
Он использует длинные маски `H595` и `T405`, независимые integer/pair
пересчёты, сохранённые quotient probes, exit/tube reports и направленное
рациональное округление.

### 3.2. Откуда берутся концы интервала

Нижний конец для `a*`:

```text
3.665644514600
```

получен из

```text
results/followup_a100/bk_v2/cover/quotient_window_h15_t11.json
```

В этом файле зафиксировано:

```text
plane_a_star_gt = 3.665644514600
quotient_optimum_lt = 3.668853
quotients: H=15, T=11
plane_upper_bound = false
```

Верхний конец для `a*`:

```text
4.220116245781
```

получен из усиленных H595/T405 contractions. Точные макроскопические
множители перечислены в:

```text
results/followup_a100/bk_v2/cover/precision_h595_t405_h15_t11.json
analysis/site_h595_certificate.py
analysis/site_h595_prices.py
analysis/site_t405_collect.py
```

При сохранении нижнего конца нужно получить

```text
a* <= 3.765644514600
```

для ширины `0.1`. Это требует plane-rate lower bound

```text
tau* >= 1/3.765644514600
     >= 0.26555878976967732067...
```

В экспоненциальной форме ориентир равен

```text
exp(tau*) >= 1.3041595232065819...
```

Для примитивного T-шага ориентир:

```text
exp(tau_T_primitive) >= 1.0925556628...
```

Значения являются целевыми ориентирами для направленного выбора рациональных
весов. Они сами по себе сертификатом не являются.

### 3.3. Более новая ветвь H596

Сохранён отдельный результат:

```text
results/followup_a100/10943/out/exit_only_h596w9_t402_t404_59595.json
```

Он сообщает

```text
p* in (0.585053, 0.601971)
a* in (3.665644514600, 4.324393232623)
width(a*) = 0.658748718023
```

Метод помечен `verified: true`, `strict: true`, но JSON явно содержит

```text
inherited_from =
results/followup_a100/bk_v2/cover/precision_h599w9_t402_t404_h15_t11.json
inherited = ["p_star", "a_star.lower"]
```

Эта ветвь слабее H595/T405 по верхнему концу `a*`. Её следует использовать
для аудита и понимания цепочки H596, сохраняя H595/T405 как основной базовый
результат.

Основные файлы H596:

```text
analysis/site_h596_certificate.py
analysis/site_h596_upper.py
results/followup_a100/bk_v2/cover/precision_h596w9_t402_t404_h15_t11_59595.json
results/followup_a100/bk_v2/cover/via97_h596w9_t402_t404_h15_t11_59595.json
```

H596 использует, среди прочего, RMQ `#3204`, `#3110`, `#3103` и GPUQ
результаты `#8281`, `#8343`, `#8345`, `#8380`, `#8381`, `#8403`, `#8408`,
`#8447`; отдельная проверка верхнего конца запускалась как GPUQ `#10943`.

### 3.4. Широкая проверка знаков

Есть условный широкий сертификат:

```text
results/followup_a100/site_crossover_certificate_broad_audited_final.json
```

Он даёт

```text
p* in (11/20, 13/20) = (0.55, 0.65)
```

и подтверждает направление знаков на широких концах. Это полезная проверка
цепочки `H/T`, но она не заменяет узкий результат.

### 3.5. Односторонний probe около численного crossing

Файл

```text
results/followup_a100/site_a_star_lower_H6964_T7846.json
```

использует `p_probe=5923/10000`, H GPUQ `#6964` и T GPUQ `#7846`. Он даёт

```text
a* >= 2.241096655623
```

и не определяет знак `g(p_probe)`. Это диагностический результат, который
слабее нижнего конца H595/T405.

---

## 4. Что уже было сделано

### Этап 1. Теоретическая постановка

1. Сформулирована модель треугольно-сотовых мозаик с логарифмической шириной
   редких коридоров.
2. Выведен баланс `n*exp(-tau*w)` и уравнение `a*tau=1`.
3. Разделены H-фон и T-фон.
4. Для site-модели введён matching graph.
5. Зафиксирован перевод примитивного T-шажка в макроскопическую единицу
   через множитель `3`.
6. Написаны рабочие версии теоремы и журнальной формулировки:

```text
paper/rare_corridors.md
paper/rare_corridors_journal.md
paper/rare_corridors_theorem.md
```

### Этап 2. Численные ориентиры

1. Запущены pure-strip transfer calculations.
2. Получены corrected finite-width roots и коэффициенты:

```text
results/followup_a100/site_strip_decay_corrected.json
```

Ключевые значения:

| W | `p_W` | `a_W` |
|---:|---:|---:|
| 1 | 0.61060932 | 1.01358623 |
| 2 | 0.59710675 | 1.87086248 |
| 3 | 0.59389015 | 2.40449949 |
| 4 | 0.59305488 | 2.76315169 |
| 5 | 0.59273015 | 3.01649368 |
| 6 | 0.59257260 | 3.20024116 |

3. Проведены site Newman–Ziff corridor campaigns на A100:

```text
jobs #6922--#6927: n = 32, 64, 128, 256, 384, 512
jobs #6928--#6930: targeted widths
```

Данные:

```text
results/followup_a100/log_corridors_site_full.csv
results/followup_a100/log_corridors_site_target.csv
```

Они поддерживают навигационную оценку

```text
p* approximately 0.5923
a* approximately 3.76
```

Эти числа имеют Level D/E: конечные торы, статистическая ошибка и
экстраполяция по ширине остаются источниками погрешности.

### Этап 3. Fixed-width transfer certificates

Созданы и проверены:

```text
analysis/interval_perron.py
analysis/interval_open_strip.py
analysis/site_cylinder.py
analysis/open_strip.py
```

Для фиксированного finite strip строится конечный неотрицательный оператор.
Outward-rounded Collatz–Wielandt bounds дают интервал для его spectral radius.
Это строгий Level B результат для конкретной ширины. Переход к plane rate
осуществляется отдельным сравнением с открытой полосой или quotient lift.

Ключевые строгие fixed-width файлы:

```text
results/followup_a100/interval_open_site_H_w6.json
results/followup_a100/interval_open_site_H_w9_p5923.json
results/followup_a100/interval_open_site_H_w10_p5923.json
results/followup_a100/interval_open_site_T_w6_p045.json
results/followup_a100/interval_open_site_T_w7_p4073.json
results/followup_a100/interval_open_site_T_w7_p4077.json
```

### Этап 4. Исправление первой версии plane exits

Старая реализация `site-finite-box-v1` исключена из доказательной цепочки.
В ней:

1. внешний site при выходе учитывался дважды;
2. для двух H-орбит использовался корень orbit zero.

Все JSON и crossover summaries, зависящие от v1, имеют историческую ценность
для сравнения. Их нельзя использовать в новом строгом результате.

### Этап 5. Исправленная v2 plane-exit схема

Созданы:

```text
analysis/site_strip_certify.py
analysis/site_frontier.cpp
analysis/site_frontier_numba.py
analysis/site_exit_replay.py
analysis/site_exit_bridges.py
analysis/site_exit_tubes.py
analysis/plane_rate_summary.py
```

Схема использует:

1. `site-finite-box-v2`;
2. no-pruning frontier enumeration;
3. orbit-complete checks;
4. целочисленную шкалу `2^128`;
5. atomic orbit checkpoints;
6. independent integer replays;
7. точные рациональные `p` и `q`;
8. factor `3` для T.

### Этап 6. Quotient, cover и outer-hexagon bounds

Созданы и применялись:

```text
analysis/site_cover.cpp
analysis/site_cover.py
analysis/site_cover_apply.cpp
analysis/site_cover_bracket.py
analysis/site_cover_replay.cpp
analysis/site_cover_replay.py
analysis/site_outer_bound.py
analysis/site_outer_crosscheck.py
analysis/site_outer_transfer.py
analysis/site_price_transfer.py
analysis/site_priced_exit.py
analysis/site_quotient_window.py
analysis/site_quotient_gap.py
analysis/site_replay_audit.py
```

Эти программы проверяют quotient lifts, contact branches, outer faces,
priced transfers, integer rows и source hashes.

### Этап 7. H595/T405 и H596

Для H595/T405 были выполнены:

```text
H595: occupation 119/200, mask (14,-11,36)
T405: occupation 81/200, mask (9,-15,32)
```

Основные jobs:

```text
H595:
  RMQ #3352 — pair fourth-row completion
  RMQ #3397 — independent integer replay
  GPUQ #8408 — H tube
  GPUQ #10946 — long H run; сохранён snapshot после неполного запуска

T405:
  GPUQ #8445 — integer run
  RMQ #3419 — long pair replay
  RMQ #3424 — offline authentication
  GPUQ #12222 — исходный paired run/snapshot

Итоговые проверки:
  RMQ #3563 — строгая сборка интервала
  RMQ #3571 — независимое воспроизведение из архивов
```

H595/T405 дал текущую принятую верхнюю границу `4.220116245781`.

Для H596/T402/T404 были выполнены независимые rows, selectors, tubes,
quotient probes, priced sweeps и source-hash audits. Эта ветвь дала верхнюю
границу `4.324393232623` и остаётся вспомогательной.

### Этап 8. Дополнительные проверки

Проводились:

1. проверки parent relations;
2. проверки cylinder gap;
3. малая точная T405 microcheck;
4. проверки selector geometry;
5. проверки cycle-window corrections;
6. независимые replays больших сохранённых integer reports;
7. source SHA-256 audits;
8. Lean-проект для логического ядра.

Lean-проект:

```text
formalization/rare_corridors
```

Сборка была выполнена RMQ `#4056`. Lean проверяет дедукции из явно переданных
структур-гипотез. Pure-graph decay, bridge estimates, LSS coarse graining,
matching-star geometry и duplicate-exit estimate остаются внешними входами.

---

## 5. Что уже проверено и что ещё не доказано

### Проверено на уровне конечной комбинаторики или конечного оператора

1. Геометрия H/T клеток и масок.
2. Exact state generation для малых transfer operators.
3. Fixed-width Perron intervals с outward rounding.
4. Integer encodings и направления округления.
5. H/T row comparisons.
6. T factor-3 conversion.
7. Source hashes, job receipts и atomic checkpoints.
8. Небольшие exhaustive tests для exit rules и T405 local geometry.

### Остаётся внешним математическим входом или требует научного аудита

1. Полный переход от finite quotient/open strip к plane rate.
2. Универсальность некоторых bridge estimates.
3. Полная независимая проверка matching-graph star representation.
4. Непрерывность и строгое убывание `g`.
5. Аналитические разделы о двусторонней ошибке цилиндра.
6. Uniformity по occupation в некоторых асимптотических леммах.

В `paper/rare_corridors_journal.md` sections 9.2–9.7 являются рабочей
аналитической программой. Аудит 26 декабря 2026 г. обнаружил неверное
направление FKG-ссылки в старой формулировке §9.5 и другие места, где нужны
явные леммы.

---

### Отдельная первая статья

Параллельно завершён пакет пересмотра первой статьи `EX12797` и выполнена
повторная отправка 29 декабря 2026 г. Этот пакет относится к отдельной
работе и не содержит rare-corridor calculations.

Материалы первой статьи находятся в:

```text
reports/EX12797/revision/package/
```

При продолжении этой задачи результаты `EX12797` нужно хранить отдельно от
`results/followup_a100`. Коммитов и push для текущего передаточного пакета
не выполнялось.

---

## 6. Главная вычислительная цель

### 6.1. Формальный критерий успеха

Новая запись должна содержать:

```json
{
  "verified": true,
  "strict": true,
  "p_star": {"lower": "...", "upper": "..."},
  "a_star": {
    "lower": "...",
    "upper": "...",
    "width": "..."
  },
  "sources": {},
  "assumptions": []
}
```

и удовлетворять:

```text
0 < p_lower < p_upper < 1
p_upper - p_lower <= 0.1
a_upper - a_lower <= 0.1
```

Для всех rational inputs нужно сохранять строки вида `"119/200"`,
`"81/200"`, `"2963/5000"`. Десятичные числа могут использоваться для
чтения, но финальный sign test должен иметь exact rational или exact binary
endpoint.

### 6.2. Минимальная проверка нового crossover certificate

Нужны четыре совместимые plane-rate bounds:

```text
H at p_minus
T at 1-p_minus
H at p_plus
T at 1-p_plus
```

и строгие знаки:

```text
tau_H(p_minus) > tau_T(1-p_minus)
tau_H(p_plus)  < tau_T(1-p_plus)
```

Используемый проверяющий скрипт:

```text
analysis/site_crossover_certificate.py
```

Он требует:

1. методы `site-plane-rate-interval-v2`;
2. matching-compatible T geometry;
3. exact occupations;
4. compatible open-strip and exit sources;
5. rate scale `1` для H и `3` для primitive T exits;
6. valid source metadata;
7. outward rounding.

### 6.3. Минимальная проверка нового `a*` bound

Нужна plane-rate lower bound для общей crossover rate. Существующие
фиксированные полосы дают plane-rate upper bounds и полезны для нижнего конца
`a*`. Для верхнего конца `a*` требуется строгий lower bound на `tau*`, обычно
через weighted first-exit contraction, priced exits, quotient obstruction или
другую доказанную plane construction.

---

## 7. Наиболее перспективные направления продолжения

### Направление A. Улучшить lower bound на plane rate

Цель — добиться эффективного множителя не меньше
`1.30415952320658...` в макроскопической единице.

Рабочие идеи:

1. увеличить и оптимизировать finite exit masks;
2. использовать joint exits, когда два выхода имеют общего родителя;
3. явно учитывать заведомо закрытых соседей;
4. применять priced continuation с несколькими типами выхода;
5. использовать цикл-ориентированный criterion для потерь на цилиндре;
6. сравнивать несколько высот выхода через exact rational weights;
7. проверять каждый новый selector на исходном no-pruning graph.

Полезные модули:

```text
analysis/site_strip_certify.py
analysis/site_exit_replay.py
analysis/site_exit_bridges.py
analysis/site_exit_tubes.py
analysis/site_priced_exit.py
analysis/site_price_transfer.py
analysis/site_rim_bound.py
analysis/site_rim_certificate.py
analysis/site_cycle_window.py
analysis/site_cycle_window_check.py
analysis/site_induced_exit.py
```

Принцип работы:

1. сначала провести маленький exact pilot;
2. зафиксировать geometry fingerprint и source hashes;
3. проверить raw rows;
4. проверить independent pair/integer replay;
5. доказать строгую contraction inequality;
6. только затем запускать длинный sweep;
7. каждую орбиту и независимую часть сохранять атомарно.

### Направление B. Группировка выходов шестиугольника

В отчёте указано, что при радиусе примерно `R=1700` условная ширина по
`a*` могла бы стать меньше `0.1`. Файл бюджета:

```text
results/followup_a100/bk_v2/cover/hexagon_size_r1700.json
```

Текущий статус: константы бюджета проверены, реальные вероятности в больших
областях ещё не вычислены. Для T оценивалось около `26,004,901` узлов.

Эта ветвь может дать существенное усиление, если:

1. state space будет представлен компактно;
2. расчёт будет разбит на checkpoints;
3. matching geometry будет проверена до запуска;
4. все row bounds будут сохранены в integer form.

### Направление C. Большие quotient widths

Есть бюджет для `H92/T93`:

```text
results/followup_a100/bk_v2/cover/quotient_unordered_h92_t93.json
```

В нём явно указано:

```text
operators_evaluated: 0
numerical_bracket: false
```

Это план и проверка достаточности размеров. Он не является выполненным
операторным сертификатом.

Даже текущие widths H15/T11 уже очень велики:

```text
H15: около 1,552,285,785 состояний
T11: около 286,322,870 состояний
```

Текущий `future-graph-v1` имеет ограничения по индексам и геометрии.
Перед запуском H92/T93 нужно сначала сделать малый memory/state pilot и
подтвердить checkpoint/restart protocol.

### Направление D. Cycle criterion на H15/T11

Для пробной пары `p=0.5923`, `1-p=0.4077` проверены поправки от усечения по
высоте:

```text
H correction < 0.004746426559
T correction < 0.004810345490
```

Источники:

```text
results/followup_a100/bk_v2/cover/cycle_window_h15_t11_p5923.json
analysis/site_cycle_window.py
analysis/site_cycle_window_check.py
```

Для ширины `0.1` нужны дополнительные внутренние суммы примерно не выше
`0.99` для соответствующих корней. Эти суммы пока не получены.

### Направление E. Длинная H595/T405 маска с новым правилом

Ограничение, полученное для точных selector probabilities на короткой
T404/H15 схеме, показывает, что простая оптимизация короткой маски не достигнет
целевой ширины. Это проверено в:

```text
results/followup_a100/bk_v2/cover/triangular_v4_exact_selector_limit.json
```

Следующий тест должен менять геометрию или правило продолжения. Повторная
недельная оптимизация только тех же коротких selector weights имеет низкий
приоритет.

---

## 8. Команды для проверки базового состояния

Работать из корня репозитория. Сначала:

```powershell
git status --short
git diff --stat
git branch --show-current
Get-Content AGENTS.md
```

Локальные быстрые тесты:

```powershell
python -B -m unittest discover -s analysis -p "test_followup.py"
python -B -m unittest discover -s analysis -p "test_site_certify.py"
python -B -m unittest discover -s analysis -p "test_algorithm_upgrades.py"
python -B -m unittest discover -s analysis -p "test_site_parent_relations.py"
python -B -m unittest discover -s analysis -p "test_site_cylinder_gap.py"
python -B -m unittest discover -s analysis -p "test_t405_joint_micro.py"
```

Проверка принятого H595/T405 сертификата:

```powershell
python -B -u analysis/site_h595_certificate.py `
  --check results/followup_a100/bk_v2/cover/precision_h595_t405_h15_t11.json
```

Для полного воспроизведения нужны все входы из `sources` в сертификате.
Скрипт проверяет их SHA-256 и завершится ошибкой при изменении входов.

Проверка H596 exit-only цепочки выполняется только отдельным новым draft
path, который указан внутри `sources` H596:

```powershell
python -B -u analysis/site_h596_upper.py `
  results/followup_a100/bk_v2/cover/via97_h596w9_t402_t404_h15_t11_59595.work/proposal_HT.json `
  --check results/followup_a100/10943/out/exit_only_h596w9_t402_t404_59595.json
```

Если путь draft отсутствует в конкретной копии репозитория, сначала нужно
восстановить соответствующий архив из
`results/followup_a100/bk_v2/cover/precision_h596w9_t402_t404_h15_t11_59595.zip`.

Проверка формального ядра:

```powershell
Set-Location formalization/rare_corridors
powershell -NoProfile -ExecutionPolicy Bypass -File build.ps1
```

Историческая успешная сборка Lean выполнялась заданием RMQ `#4056`.

---

## 9. Правила для тяжёлых запусков

Перед первым тяжёлым локальным запуском в новой сессии:

```powershell
& 'C:\Cursor\resources_manager\bin\rmq.cmd' guide
& 'C:\Cursor\resources_manager\bin\rmq.cmd' top
```

Короткий pilot:

```powershell
& 'C:\Cursor\resources_manager\bin\rmq.cmd' run `
  --cpu 1 --ram 2 --time 10m -- `
  python -B analysis\some_script.py ...
```

Долгий checkpointed job:

```powershell
& 'C:\Cursor\resources_manager\bin\rmq.cmd' submit `
  --cpu 1 --ram 8 --time 8h --preempt requeue `
  --name rare-corridor-new-mask -- `
  python -B analysis\some_script.py ...
```

Требования:

1. использовать честные `--cpu`, `--ram`, `--time`;
2. сообщать номер RMQ job;
3. не обходить очередь;
4. не использовать GPU без подходящей заявки;
5. не запускать тяжёлый Python/C++ процесс напрямую;
6. использовать `RMQ_PROGRESS_FILE`, если скрипт не пишет `tqdm`;
7. сохранять atomic checkpoints после каждой независимой орбиты, строки,
   ширины или batch;
8. писать новые result paths;
9. не перезаписывать старые JSON;
10. при `StateLimit` считать результат вычислительным пределом, а не
    математическим опровержением.

A100 jobs отправляются через:

```text
run/gpuq_percy.sh
```

Старые job IDs не нужно повторно отправлять. Для новой попытки использовать
уникальное имя и отдельный bundle directory.

---

## 10. Жёсткие запреты и типовые ошибки

1. Не применять ordinary planar dual для site T branch.
2. Не менять и не убирать factor `3`.
3. Не использовать `site-finite-box-v1`.
4. Не использовать старые summaries, которые зависят от v1.
5. Не выдавать finite-cylinder root за plane certificate.
6. Не выдавать A100 Monte Carlo или strip extrapolation за строгую границу.
7. Не использовать `noncrossing` compression для произвольного matching
   graph без geometry-specific proof и exact test.
8. Не менять edge orientation, orbit numbering или displacement convention.
9. Не использовать decimal p/q там, где команда принимает `Fraction`.
10. Не делать `git reset --hard`, broad deletion или overwrite чужих результатов.
11. Не считать scheduler acceptance доказательством завершения расчёта.
12. Проверять `exit.json`, job log, output JSON и source hashes.

---

## 11. Как должен выглядеть новый результат

Для каждой новой попытки сохранить:

```text
results/followup_a100/<descriptive-name>.json
results/followup_a100/<descriptive-name>.checkpoints/
```

JSON должен содержать:

```text
method
family / mode
exact occupation p
exact tilt q
mask / geometry
width / height / period
state_limit
peak_states
frontier_pruning
rate_scale
verified
strict
sources
source_sha256
job IDs
numerical values
evidence level
limitations
```

После каждого крупного расчёта выполнить:

1. raw output validation;
2. independent replay;
3. source hash validation;
4. relevant unit tests;
5. `plane_rate_summary.py`, если объединяются exit и strip;
6. `site_crossover_certificate.py`, если строится p bracket;
7. независимую проверку outward rounding.

Финальный handoff должен сообщить:

```text
outcome
changed files
result paths
tests and skipped prerequisites
evidence level
parameters
RMQ/GPUQ job IDs
resource request and peak memory
remaining plane/width/statistical limitations
```

---

## 12. Минимальный набор файлов для передачи вместе с этим документом

Если нейросеть получает весь репозиторий, этого Markdown-файла достаточно как
карты работы.

Если передаётся отдельный архив, включить минимум:

```text
AGENTS.md
reports/rare_corridors_interval_narrowing_handoff_ru.md
reports/site_crossover_certificate.md
reports/rare_corridors_progress_ru_2026-12-20.md
reports/rare_corridors_audit_ru_2026-12-26.md
reports/rare_corridors_lean_audit_ru_2026-12-26.md

paper/rare_corridors.md
paper/rare_corridors_journal.md
paper/rare_corridors_theorem.md

analysis/site_h595_certificate.py
analysis/site_h595_prices.py
analysis/site_h595_collect.py
analysis/site_t405_collect.py
analysis/site_h596_certificate.py
analysis/site_h596_upper.py
analysis/site_crossover_certificate.py
analysis/site_strip_certify.py
analysis/site_exit_replay.py
analysis/site_replay_audit.py
analysis/site_cover.py
analysis/site_cover_bracket.py
analysis/site_cover_replay.py
analysis/site_outer_bound.py
analysis/site_outer_crosscheck.py
analysis/site_price_transfer.py
analysis/site_priced_exit.py
analysis/plane_rate_summary.py
analysis/interval_open_strip.py
analysis/interval_perron.py

results/followup_a100/bk_v2/cover/precision_h595_t405_h15_t11.json
results/followup_a100/bk_v2/cover/precision_h595_t405_h15_t11.zip
results/followup_a100/bk_v2/cover/quotient_window_h15_t11.json
results/followup_a100/bk_v2/cover/hexagon_size_r1700.json
results/followup_a100/bk_v2/cover/triangular_v4_exact_selector_limit.json
results/followup_a100/site_strip_decay_corrected.json
results/followup_a100/log_corridors_site_full.csv
results/followup_a100/log_corridors_site_target.csv
```

Для полного H595/T405 replay потребуются все файлы, перечисленные в поле
`sources` основного сертификата, включая RMQ/GPUQ receipts и сохранённые
integer reports.

---

## 13. Готовый prompt для следующей нейросети

Работай в репозитории
`C:\Cursor\Math_problems\percolation_k_uniform`.
Прочитай `AGENTS.md` и этот handoff-файл до изменения кода или запуска
тяжёлых вычислений.

Продолжи задачу сужения строгих plane intervals для site rare-corridor
crossover. Базовый принятый результат:

```text
p* in (0.585053, 0.601971)
a* in (3.665644514600, 4.220116245781)
```

Нужно получить строгий результат с шириной интервала по `a*` не больше `0.1`.
Требуемый ориентир при сохранении нижнего конца:

```text
a* <= 3.765644514600
tau* >= 0.265558789769677...
exp(tau*) >= 1.30415952320658...
```

Сначала проверь H595/T405 certificate и его source hashes. Затем выбери
вычислительно содержательное направление: улучшение weighted-exit/priced
contraction, проверенная группировка выходов, cycle criterion или безопасная
реализация большего quotient. Проведи маленький pilot, оцени state count и
RAM, после этого ставь долгий job через RMQ или GPUQ с checkpoints.

Сохраняй factor `3` для primitive T step. Используй site matching graph.
Используй только v2 no-pruning certificates и независимые integer replays.
Каждый новый результат записывай в новый JSON с hashes, job IDs, parameters,
verification status и evidence level. Не называй finite-width estimate,
Monte Carlo или extrapolation plane certificate.

Остановись после каждого крупного этапа с проверяемым результатом и сообщи:
какие файлы изменились, какие jobs завершились, какие тесты прошли, какой
получен строгий интервал и какие ограничения остаются.

---

## 14. Итоговый статус на момент передачи

Рабочая доказательная база уже даёт строгий вычислительный интервал для
`p*` ширины `0.016918`. Для `a*` принят интервал ширины `0.554471731181`.
Численные finite-width и A100 данные устойчиво указывают на область
`p* approximately 0.5923`, `a* approximately 3.76`.

Следующая задача имеет ясный численный критерий: усилить plane-rate lower
bound до уровня, достаточного для `a*` width `<=0.1`, затем повторить полный
source-hash и arithmetic audit. Аналитические claims о бесконечной плоскости
нужно отделять от машинного сертификата и явно перечислять среди
предположений.
