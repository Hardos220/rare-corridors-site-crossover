# Lean-аудит редких коридоров

Дата: 26 декабря 2026 г.

## Что формализовано

В `formalization/rare_corridors` создан отдельный проект Lean 4.37.1 с
Mathlib `v4.37.1`. В исходниках нет `sorry` и `admit`.

Lean-проверяемое ядро включает:

1. существование нуля crossover-функции по IVT;
2. единственность нуля по строгому убыванию;
3. принадлежность нуля внутренности интервала;
4. существование и единственность решения `a * tau(p) = 1`;
5. endpoint/interior definition of the corridor curve;
6. matching-complement `p_matching = 1 - p`;
7. множитель `3` для перехода от primitive triangular height к
   macroscopic height;
8. squeeze-теорему для coarse-graining barriers;
9. вывод верхней cylinder-оценки из duplicate-exit bound;
10. точное рациональное тождество T405.

## Граница формализации

Следующие утверждения пока являются явными входами структур
`BridgeInput`, `CoarseGrainingInput` и `CylinderInput`:

- exponential decay и свойства pure-graph rate;
- many-start bridge estimate;
- supercritical crossing estimate;
- LSS coarse-graining;
- matching-graph/star geometric representation;
- duplicate-exit estimate для transverse quotient.

Они не скрыты за `sorry`: дальнейшие теоремы принимают их как поля
гипотез. Поэтому успешная сборка означает проверку всех дедукций из этих
входов, но не завершённую формализацию бесконечной плоскостной
перколяции.

## Техническая проверка

Сборка выполняется командой:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File build.ps1
```

Перед сборкой Mathlib был зафиксирован на `v4.37.1`, поскольку `master`
требовал Lean 4.38.0-rc2. Все финальные вычисления выполнялись через RMQ.

Финальная сборка выполнена заданием **RMQ #4056**:

```text
Build completed successfully (18459 jobs).
exit code 0
время 11:18, пик RAM 2.2 ГБ
```

`#print axioms` для всех девяти entrypoint-теорем показывает только
стандартные `propext`, `Classical.choice` и `Quot.sound`; `sorryAx` отсутствует.
Проверка исходников подтверждает нулевое число `sorry` и `admit` во всех
файлах `RareCorridors/*.lean`.

`#print axioms` в Lean перечисляет аксиомы доказательства, но не поля
структур, переданные параметрами теоремы. Поэтому `Main.lean` теперь отдельно
печатает `BridgeInput`, `CoarseGrainingInput`, `CylinderInput` и
`SandwichInput`; именно их поля являются явными внешними входами.

## Независимый аудит bridge и coarse-graining

| Математический шаг | Объект Lean | Что действительно проверено |
|---|---|---|
| Many-start bridge lower bound | `BridgeInput.bridge_lower`, `bridge_core` | Неравенство выводится из явного поля структуры. Доказательство BK, второго момента, terminal events и геометрии моста не формализовано. |
| No-bridge upper bound (paper (4.2)) | отдельного поля нет | Этот верхний bound в Lean-интерфейс пока не внесён; он остаётся частью внешнего математического входа статьи. |
| LSS/coarse-graining limit | `CoarseGrainingInput.limit`, `coarse_graining_limit_core` | Сам предел `threshold n (w n) → limiting_curve a` принят как поле. Построение support, range и применение LSS не доказаны в Lean. |
| Squeeze between barriers | `SandwichInput.middle_tendsto`, `coarse_graining_core` | Это полностью доказанный общий squeeze-шаг из двух сходимостей и точечных неравенств. Связь конкретных перколяционных barriers с этой структурой остаётся внешним входом. |
| Transverse cylinder upper bound | `CylinderInput.duplicate_exit`, `CylinderInput.upper_bound`, `cylinder_core` | Проверено сложение неотрицательной части с duplicate-exit bound. Lift forest, arm sums, выбор `δ` и сам duplicate-exit estimate не доказаны в Lean. |

Таким образом, bridge и LSS не скрыты за неявными аксиомами, но их
перколяционные доказательства ещё не перенесены в Lean. В частности,
`BridgeInput.nonnegative_bridge` и `CoarseGrainingInput.logarithmic_limit`
являются проекциями явных входных полей; `SandwichInput.middle_tendsto` —
единственный из этих шагов, где содержательная общая дедукция действительно
доказана внутри Lean.

При ручной сверке рукописи обнаружена и исправлена отдельная неточность в
Lemma 4.1: из оценки (2.3) следует показатель
`tau - eta`, а не точный `tau`. В `paper/rare_corridors_theorem.md` формула
(4.2) теперь содержит `C_eta exp(-(tau - eta) ...)`, что согласуется с её
использованием в разделе 5.

Старые Python-проверки также прошли:

```text
test_site_parent_relations.py  16/16
test_site_cylinder_gap.py       6/6
test_t405_joint_micro.py        2/2
```

## Существенное ограничение

Это полная Lean-проверка формального ядра и всех дедукций из его входов. Она
не является полной формализацией перколяции с нуля: pure-graph decay, bridge,
LSS, matching-star geometry и duplicate-exit estimate остаются внешними
входами или неформализованными частями интерфейса. Следовательно, `exit code
0` не превращает эти внешние математические входы в доказанные внутри Lean
теоремы.
