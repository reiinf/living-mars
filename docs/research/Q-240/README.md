# Q-240 — трассировка выпадений кадров при 799% и точный relief pair

Research-only LM-09, не изменение IX/site/workflow, никакого self-deploy. Задача: почему даже Q234 иногда дёргается при одинаковом масштабе, не перепутать callback timing с видимой картой и не лечить непричастный декодер/график.

## Фактический стенд

Shared exact Q234 stage восстановлен из текущего source HEAD 0b6add… (docs-only последующие изменения) и locked Q210 cold/warm 792/822 записей и точных rollups. Manifest, history identity, 87 immutable assets, весь published Q234 renderer files совпадают с архивными Q234 descriptors; только content-addressed staging IDs новые. `instrument.py` добавляет timing marks в disposable preview modules (globe geometry/raster/DOM/blit, actual renderState + surface/interval/comparison charts, snapshot parse/validate/deepFreeze/overlap, rollup parse/validate, async IO/SHA/gzip, package prep, tile-loader/worker bitmap/gray). Контрольная трассировка не меняет ни формулы пикселя, ни cache policy, ни данные. Chrome **151.0.7922.34** locked, Node24.24.0, Playwright1.62.1; localhost, 390/320 CSS px DPR2 mobile emulation, 1440 DPR1 desktop, фиксированный UTC.

Одна реально вводимая touch/mouse pan trajectory: exact zoom из 17 последовательных ×1.13 от1 (=7.986077845… ~799%), старт yaw0.25/tilt0.20, 42 движения в одну сторону от центра к +44% ширины, вертикальная дуга 7%, целевой interval55ms. Реальные timestamps и задержки dispatch сохранены; не утверждаем точное совпадение wall time. Это calibrated crossing longitude seam. После отпускания ждём **полный settled Canvas, fine coverage=1, ready, in-flight=0**, записываем естественную конечную камеру, затем детерминированно ставим exact yaw0.10/tilt0.20 и сравниваем весь RGBA SHA на архивном дне2. Независимый uninstrumented Q234 oracle открывается реально отдельно на каждой ширине.

Три состояния, каждое 3 повторности на каждой ширине, чередуем порядок (steady→package→cold; cold→steady→package; package→cold→steady):

- **steady:** обе стороны seam заранее реально декодированы, 0 дополнительных tile HTTP и decode в пане. 
- **package:** те же тёплые плитки, через настоящий refresh button запускается чтение новой immutable редакции, задерживаем первый actual chunk response до 8-го движения; release во время pan, на 18-м движении обычное событие archive-range запрашивает day2, меняя реальный UI и charts. У Q234 atomic lease текущая редакция не может быть заменена посреди активного drag/изменения cursor; candidate reader действительно gzip/verify/read, commit отклонён. После settle повторный настоящий refresh проходит, тот же exact Canvas/архив. Это **не** искусственный обход lease/форсированная неверная замена. 
- **cold:** начальная 799% карта полностью settled, но соседний seam tile ещё не загружен. Та же траектория реально переносит coarse/fine need на два новых verified WebP; измеряем время до восстановления 12K после отпускания.

## Что именно измеряли

CDP Tracing с `devtools.timeline`, frame timeline, `blink.user_timing`, cc/viz/graphics.pipeline/v8.gc etc; marker timestamp связывает trace и performance.now в iframe. Архивируем выбранные события с thread role и raw timings, SHA исходного полного локального trace.gz; полные большие трассы воспроизводятся скриптом, в repo не дублируются. **Не физический display**: `STEP_FINISH_BUFFER_SWAP` из actual headless Viz (software compositor) — proxy видимого output; `DrawFrame` и BeginFrame, PipelineReporter states. Несколько fork PipelineReporter на одну последовательность могут одновременно отчитаться presented/dropped; группируем по source+sequence+layerTree, не приравниваем dropped fork к потерянному физическому кадру. Отдельно RAF missed slots от actual BeginFrame периода, RAF callback-execution gaps, observed Canvas render-serial changes, longest output stall (включая начало/конец active interval), input arrival gaps и input→следующий map render→software output proxy. Одно новое изображение при каждом входном событии не обязательно требуется: приложение намеренно ограничивает motion frame (32 ms), input interval55ms, no-damage compositor кадр не является автоматически лагом.

Периоды активности main-thread JS, explicit canvas raster/geometry, layout/paint, GC, commit wait, snapshot/rollup sync verify и charts считаются **union overlapped intervals**, не сумма вложенных длительностей. Async package/tile/gzip elapsed включает ожидание, не CPU. Worker gray/bitmap и compositor raster отдельно. Для longest output gap считаем пересечения категорий и число фактически доставленных input moves; отсутствие input не доказывает, что пользователь не двигал палец, т.к. CDP/host и renderer тоже могут задержать доставку. Метрика restoration от фактического pointerup до check полного settled состояния (20ms polling upper bound, отдельно первый наблюдаемый ready rAF), содержит намеренную 180ms hold + полный raster + возможную cold decode. 

## Диагноз Q234 до исправления

Все 27 traced runs и 3 independent uninstrumented oracle passed (точные settled RGBA), 205 assertions, 2253 HTTP, denied=0. В 9 steady runs отсутствовали tile decoder/network work, однако software output stalls всё равно возникали. 390px/steady longest output gaps 213.7, 113.4, 105.2ms; longest delivered-input gaps в тех же прогонах 216.5, 100.6, 116.5ms. В самом длинном software gap обычно 0–1 доставленных moves; это не доказывает внешний источник задержки, но нельзя целиком списать этот gap на compositor. На 390px actual active pan main JS globe raster union ~617–820ms, geometry около 186–212ms; GC от ~34 до 95ms, layout/paint ещё отдельный вклад, внутри longest gap бывает большой raster/GC либо задержка input. Actual render→software-output p95 обычно единицы–десятки ms; Viz draw/compositor work заметно меньше renderer raster. 

Actual package phase в измеренных 9 прогонах: snapshot + rollup synchronous verify union примерно **10–20ms за весь pan**, surface/interval/comparison charts суммарно ~0.2–0.7ms, весь renderState несколько–десяток ms. Async package preparation включает gated IO и elapsed ожидание, не CPU. Хуже warm stalls без этих работ уже встречаются; нельзя оправдать перенос/отключение chart/update только этим экспериментом. Actual gated refresh lease rejects, retry succeeds exactly, поэтому не пытались обойти atomic boundary.

Cold каждый раз два новых WebP HTTP и два worker decode (один coarse, один fine), main coarse=0. На desktop14xx восстановление full 12K после отпускания дольше: примерно 415/414/615ms против ~265–300ms warm; после up measured full raster union в одном cold run ~253ms. Это сочетание 180ms намеренной settle hold, full-size raster и cold decode/arrival, а не только сетевой fetch. Браузерная trace сама добавляет overhead (много native events, marks); окончательный вывод о hot functions дополнительно проверен **без tracing instrumentation**: 3 независимых actual CPU profiles на unmodified Q234 390 steady. Sample-weight self ms:
- `draw` 344 / 374 / 308;
- `fastRelief` 307 / 310 / 277;
- `geometry` 186 / 213 / 174.
Idle/program/GC остаются отдельными samples; это sampling weights, не точное CPU время. **Доминирующая измеренная работа в renderer — raster (особенно relief sampler) и затем geometry; причина всех редких кусков end-to-end stall не идентифицирована.** Package/chart не доминирует в этой постановке.

## Малый exact fix по найденному hot function

В Q234 per pixel при смешении fine и coarse один и тот же normalized longitude/latitude переводится в обе 12K/6K сетки независимо, generic helper мультиплексирует два типа required masks и nullable fine result. В Q240 `candidate.py` делает внутренние numeric `pairFine`/`pairCoarse`, при fine sample один раз вычисляет xx/yy, coarse использует xx×0.5 и min(3071, yy×0.5) (поскольку размеры ровно вдвое; lower-pole clamp сохраняется). Exact original floating-point correction ((u+1)-1) неизменна. На seams/last polar row сохраняются оригинальные публичные fallback samplers. Fine missing внутри hot loop — numeric NaN, наружный публичный `fastRelief` null contract не трогаем. Условные coarse fallback, blend order, fine/needed counts и source coverage те же. Никаких новых arrays, изменения cache budget или quality cap, новых карт/солвера.

Независимый unit against unmodified exported Q234 sampler: **2 812 952 assertions**, 200 923 normalized random/Float32/geographic-seam/pole/edge coords, 8 сочетаний missing/nonmissing и fine weight 0/.05/.43/1; bitwise numeric result, requested coarse mask и fine counts, exact sum. Isolated Node hot interior pair, 100k actual-like coords ABBAAB, baseline8.59/8.33/8.17ms → candidate5.43/5.18/5.61ms, exact checksum. Это microbenchmark отдельного sampler, не FPS. Candidate `fix-plain` меняет только globe.js; `fix` добавляет те же marks что control, rehashed immutable descriptor, same physical rows and assets.

## Actual повторная проверка fix

54 traced runs total (27+27), по три повторности каждого состояния и ширины, два отдельных uninstrumented Q234 oracle triplets; 410 actual traced-browser assertions, 4506 HTTP, denied=0. Все exact settled world RGBA SHA/metadata совпали с исходной Q234: actual natural pan endpoint проходит full 12K restore, затем deterministic camera parity. Дополнительные четыре слоя world/elevation/thermal/environment на всех трёх ширинах (12 layer пары) exact SHA исходной Q234 vs fix-plain. Полные исходные repeated metrics в summary.json и compressed traces. Ни один outlier не отброшен.

Таблица: медиана трёх отдельных прогонов (min–max), Q234 control → Q240 fix. RAF slots — оценка недополученных rAF периодов 60Hz, не физические кадры; output stall — longest software buffer-swap gap, включает намеренный input cadence. Raster ms/100k — p50 **наблюдённых** уникальных map frames, нормировка на raster width×height, не exact CPU.

| CSS px | case | RAF missed slots | longest software output gap, ms | full-detail restore from up, ms | raster ms/100k pixels |
|---:|---|---:|---:|---:|---:|
|390|steady|10.0 (6.0–22.0) → 12.0 (0.0–16.0)|113.4 (105.2–213.7) → 138.9 (93.6–141.5)|294.7 (285.8–319.9) → 289.7 (284.4–295.6)|16.6 (15.3–18.8) → 14.5 (7.3–15.2)|
|390|package|15.0 (12.0–17.0) → 13.0 (4.0–16.0)|141.0 (100.4–164.2) → 160.3 (115.3–237.5)|328.3 (318.7–488.7) → 308.1 (268.9–437.4)|14.6 (14.6–16.5) → 10.0 (7.7–14.2)|
|390|cold|20.0 (6.0–30.0) → 3.0 (1.0–29.0)|216.2 (76.9–287.4) → 70.7 (70.1–345.3)|312.3 (303.7–315.8) → 282.5 (273.2–354.8)|15.3 (9.1–16.0) → 7.6 (7.6–11.9)|
|320|steady|14.0 (2.0–31.0) → 13.0 (10.0–22.0)|192.2 (78.0–208.7) → 159.0 (105.8–237.8)|306.3 (268.5–308.5) → 290.8 (269.6–385.9)|18.1 (9.1–20.0) → 14.4 (11.6–15.7)|
|320|package|10.0 (8.0–18.0) → 18.0 (14.0–25.0)|120.5 (86.1–141.1) → 158.9 (128.5–195.7)|272.0 (270.0–315.9) → 262.5 (251.7–276.9)|17.1 (13.9–18.9) → 10.7 (10.0–11.7)|
|320|cold|13.0 (9.0–13.0) → 14.0 (10.0–18.0)|158.0 (118.9–162.9) → 257.3 (110.5–277.0)|296.7 (268.1–485.3) → 273.0 (260.3–302.1)|18.3 (18.1–18.4) → 12.1 (8.7–14.5)|
|1440|steady|6.0 (2.0–7.0) → 10.0 (6.0–12.0)|110.9 (105.4–112.7) → 133.1 (124.3–201.2)|269.6 (265.0–296.9) → 267.7 (255.1–284.3)|10.6 (9.8–10.8) → 8.7 (8.3–9.9)|
|1440|package|5.0 (4.0–9.0) → 4.0 (1.0–7.0)|98.8 (85.8–119.2) → 120.4 (114.5–148.5)|295.5 (273.4–296.4) → 273.0 (259.1–276.4)|10.4 (9.2–11.0) → 8.9 (8.5–9.6)|
|1440|cold|6.0 (6.0–9.0) → 9.0 (6.0–12.0)|109.8 (109.8–248.0) → 183.5 (160.6–222.9)|415.4 (414.3–614.9) → 425.5 (378.6–429.7)|9.9 (9.8–11.4) → 8.7 (8.1–11.8)|

Actual uninstrumented paired CPU profile order baseline/fix/fix/baseline/baseline/fix (390 steady). Sample-weight self relief, inclusive draw, actual map frames observed; note sampling weights and wall scheduler variability.
| mode | rep | relief self sample-weight ms | draw inclusive sample-weight ms | geometry self sample-weight ms | observed map frames |
|---|---:|---:|---:|---:|---:|
|oracle|1|286.1|968.2|221.1|42|
|fix-plain|1|235.2|928.7|259.4|42|
|fix-plain|2|257.2|1069.2|261.6|43|
|oracle|2|329.2|1010.8|277.4|44|
|oracle|3|274.6|904.5|197.3|43|
|fix-plain|3|259.5|936.1|199.9|43|

Relief self sample-weight меньше в каждом paired repeat (примерно 5–22%); inclusive draw mixed, нельзя переносить microbench 1.5× на весь renderer. Traced normalized raster p50 снижается во многих случаях, иногда adaptive policy удерживает **более крупный** moving raster (390 steady first measured edge400 vs280, package424 vs280, cold432/408 vs280); unchanged 280 floor, original max cap, no deliberate quality decrease. Longest output gap и missed RAF slots mixed, особенно 390 cold third gap345ms, 320 cold/package outliers: input delivery and other main-thread scheduling persist, no uniform end-to-end speed claim. In live visible motion (headless emulation) exact settled quality preserved, 0 warm retransmits, cold two same actual tiles, same verified data and atomic update.

**GO research** для установленного локального hot sampler и exact coordinate reuse, **NO-GO live IX**, **NO-GO blanket „лаги устранены“**. Ближайшая проверка — изолированный мобильный runner/настоящий телефон; подтвердить repeated end-to-end input→display, allocation/GC, cold restore, проверить более широкие географические trajectories. Не выключать chart/validation и не занижать settled quality: контроль не выявил их доминирования.

## Воспроизведение

`bash docs/research/Q-240/run.sh /path/locked-runtime /tmp/new-q240 /path/actual-q234-candidate` (третий аргумент — exact Q234 cold+warm store, созданный Q228/Q234 recipe; source proof confirms 792/822 actual rows). Full raw CDP trace.gz остаются в scratch; в repo 6 разделённых компактных selected traces ×9 runs, raw SHA + all page samples, CPU profiles, unit, immutable stage proof. `python -B docs/research/Q-240/verify.py` independently reconstructs input/RAF/output gaps, unique PipelineReporter, trace wall unions, CPU sample weights, exact pixels and source pins. Передать scratch work/source — re-read actual inventories and all row/rollup hashes. Every file <900000B. No live/workflow/IX modification.
