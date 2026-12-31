# Q-234 — плавность карты при ограниченной памяти (после Q228)

Изолированный research LM-09. Не изменение IX, истории, физики, карты, скорости, активных Actions, корневой страницы или публикации. Поддержаны Q222 atomic persistent-frame lease и Q223 SHA verified immutable assets, capacities и parked release. Цель: понять и уменьшить работу изображения при движении, **не** скрывать регрессии снижением settled resolution либо дополнительной RAM.

## Диагноз

В сохранённой реальной Q228 motion trace ухудшения p95 не объясняются просто сетевой или cache eviction нагрузкой. Например 390px/799% spin: Q222 instrumented control→Q228 candidate RAF p95 16,8→33,4ms; raster phase p95 17,6→34,5ms, geometry p95 около 0,1ms в обеих ветках, HTTP=0, Q228 tile evictions=0. В 390/799 drag обе ветки получили два дополнительных одинаковых tile HTTP на 623016B, Q228 evictions=0; geometry p95 10,6→19,2ms, raster p95 16,5→35,7ms. На 1440/799 drag отмечено 6 coarse evictions, HTTP 0 — возможна повторная decode из Blob. В Q228 original geometry уже переиспользуются 8 typed-array capacities при tilt, так что неверно называть каждый drag-frame новой большой allocation. В разных прогонах меняются CPU, JIT timing, preview extent, decode/GC/scheduling. Один p95 не идентифицирует причину. 

Q234 проверяет две конкретные оптимизации одновременно с независимыми counters, не подбирая разрешение под результат:

- **Exact geometry incremental update.** При неизменных width/height/radius и новом tilt повторно вычисляются географические координаты в прежней симметричной формуле Q216: x,y,z снова исходные double expressions (не использование округлённых normals). Index, normals, rim и alpha неизменного диска не стираются и не пересчитываются. После изменения размера/радиуса, нового буфера, shrink или park — полный оригинальный construction. RGB каждый frame записывается заново. В tight raster только гарантированно неотрицательный floor v заменён на integer conversion, одинаковый положительный incidence используется дважды. Не меняются shading, exact row-major indices, alpha, карта, viewport, Q216 adaptive floor280px и full stationary raster. Ни одной дополнительной большой geometry allocation.
- **Worker для 6K coarse.** Q228 уже выполнял fine decode в worker, coarse через HTML Image + main-thread Canvas с yielding row extraction. Q234 все coarse/fine verified Blob декодирует прежним рабочим worker, точный grayscale 1536²; fallback старый main path сохранён. SHA/length/pin предыдущего слоя не обходятся. Перед отложенным start проверяем всё ещё desired tile; superseded queued request пропускается без permanent error. Shared scheduler по-прежнему max2 задачи stationary, во время движения запускает не больше одной одновременно (уже начатая пара спокойно завершается, без принудительного abort/duplicate HTTP). Среди очереди coarse fallback первый, потом fine, максимум 8 queued. 
- **Quiet grace.** Видимый globe освобождает неиспользуемые decoded tiles после 3s покоя вместо 1.2s; повторный реальный gesture/preview сбрасывает таймер, так что короткие паузы не выбрасывают тёплые соседи. Окончательный cap 8 coarse+16 fine и целевой unused+2 остаются прежними. Offscreen park по-прежнему 1.2s, Canvas 1×1 + geometry/imageData=0, atlas/CTX release без изменений. Это явный компромисс: временно больше уже разрешённых decoded bytes, не безграничное хранение. Никакого изменения compressed budget (10MiB globe, 4MiB atlas, 8MiB CTX) и no cache-limit increase.

## Методика

Общий checked source c81234c… (новые docs), фактические Q228 Q210 packages восстановлены с теми же exact manifest, identity, record/rollup hashes, 87 immutable map assets, non-presentation file hashes. Сравнение Q228 control с read-only scalar allocation/decode counters vs Q234 candidate, меняются только `src/globe.js` и `src/detail-lod.js`. Реальные Chromium151.0.7922.34, Node24.24.0, Playwright1.62.1, localhost only, 390/320 CSS px DPR2 mobile emulation и desktop1440 DPR1. На каждой ширине две свежие Chrome сессии каждого варианта (ABBA/B A A B), без перезапуска iframe в hot swaps. В каждом run zoom100/184/799, actual 2.5s spin/drag, фиксированный 42-point real touch/mouse path (wall duration зависит от scheduler). Фиксированный UTC, исходная камера, exact settled Canvas hashes и metadata. Адаптивное разрешение меняется только по прежней Q216 политике; measured rows содержат размеры. Longtask observer и cumulative allocation/decode/time counters не удерживают старые render buffers. Отдельно проверяются warm/dirty/park/retention, exact worker coarse vs исходный main decode. 

### Повторная actual motion проверка

12 реальных browser runs, 563 assertions, 1244 HTTP/62 628 773 B, denied/external/page errors 0. Все 3 zoom и 4 impact layer snapshots каждого прогона совпали с Q228 exact RGBA SHA/metadata, 63 paired-oracle comparisons (3 ширины × 3 дополнительных прогона × 7 views) плюс независимое сравнение 84 views с архивными Q228 snapshots. На каждом из 6 full runs успешный atomic package swap сохранил тот же Canvas, 1 iframe, exact date/compare/journal/selection/scroll. Active drag, gated fetch drag, inverse wheel guard проверены на всех трёх ширинах; desktop расширенные offline/bad descriptor/chunk/rollup/shell/paint/omitted A/B/race/rollback/retired shell path проверки. Второй повтор делал только motion/settled/overlay, не дублировал expensive swap fault cases.

Все p95 RAF gap в ms, **обе повторности** (не скрываем outliers):

| px | zoom | Q228 spin → Q234 spin | Q228 drag → Q234 drag |
|---:|---:|---:|---:|
|390|100|16.8, 33.3 → 83.4, 16.8|16.8, 16.8 → 83.3, 16.8|
|390|184|16.8, 16.8 → 16.8, 16.8|16.8, 50.1 → 16.8, 33.3|
|390|799|16.8, 16.8 → 16.8, 16.8|33.2, 16.8 → 16.8, 16.8|
|320|100|16.8, 33.4 → 16.8, 16.8|33.4, 33.3 → 33.4, 16.8|
|320|184|16.8, 33.3 → 16.7, 33.4|16.8, 33.4 → 33.3, 33.4|
|320|799|16.8, 16.8 → 16.8, 66.7|66.6, 33.3 → 16.8, 33.3|
|1440|100|16.8, 16.8 → 16.8, 16.8|16.8, 16.8 → 16.8, 16.7|
|1440|184|16.7, 16.8 → 16.8, 16.8|33.3, 16.8 → 16.8, 16.7|
|1440|799|16.8, 16.8 → 16.8, 16.8|16.8, 16.8 → 16.8, 16.7|

Geometry непосредственно при 799% actual drag p95:
- 390px: 12,7 / 9,3 → 7,5 / 7,2 ms, 39/40 shape reuses.
- 320px: 18,9 / 14,3 → 6,9 / 12,8 ms, 40/40 reuses.
- 1440px: 8,4 / 5,8 → 7,0 / 4,6 ms, 39/39 reuses.

Таким образом **конкретная работа geometry уменьшена при каждом из шести парных high-zoom drag профилей**, но end-to-end spin/drag p95 не монотонен. Особенно 390px 100% first Q234 run (83,4/83,3ms, 15/20 longtask samples, zero decode/evictions), повтор (16,8/16,8), и 320px 799% spin (16,8/66,7). Это shared-runner variability или другой unisolated bottleneck; нет доказательства, что причиной точно был соседний процесс. Сами рабочие процессы одновременно рассчитывали другие исследования. Поэтому нельзя считать два повтора статистическим доказательством устранения любых лагов. Все измерения сохранены; не удалялся ни один неудачный результат. Никакой адаптивный pixel cap не занижен. 

### Не пустой warm grace тест + worker

Отдельный 390px actual browser test (175 assertions, 156 HTTP, 0 denied): continuous real spin, шесть exact camera restores по разным долготам (сам renderer и decode реальны), остановка, 1,75s пауза, возврат к первой камере, затем 3,4s покой. Перед паузой обе ветки удерживают 6 coarse + 9 fine tiles, нужны 0 coarse + 2 fine. Это именно 9 лишних относительно desired+2, не vacuous тест.

| Состояние | Q228 coarse / fine | Q234 coarse / fine |
|---|---:|---:|
|до короткой паузы|6 / 9|6 / 9|
|через 1,75s|2 / 4|6 / 9|
|возврат к первой камере|3 / 5|6 / 9|
|после 3,4s покоя|2 / 3|2 / 3|

Q228 делает 9 early evictions и 2 повторных decode (один coarse, один fine) при возвращении; Q234 0 early evictions и **0 повторных decode**, по одному и тому же verified compressed Blob, 0 повторных HTTP в обеих ветках. Candidate во всём moving sweep peak concurrent=1, 15 starts during moving, 6 coarse worker +9 fine worker, 0 main coarse. Это реальный выигрыш в конкретном warm сценарии, не предположение. Цена: во время grace временно сохраняются на 9×1536² = **21 233 664 B** больше decoded gray buffers, в рамках прежних caps; после 3,4s обе ветки возвращаются к одинаковому visible+2. При парковке задержка остаётся 1,2s.

Независимый actual browser decoder proof: все 8 реальных coarse 1536² WebP (8×2 359 296 bytes gray) — SHA256 и каждый gray byte совпали с отдельно выполненным исходным HTML Image/Canvas decode. Worker starts=8, fallback=0; отдельная принудительная проверка отсутствующего Worker: старый main fallback даёт точный SHA первого тайла. Реальная грязная карта: one-bit same-length Hellas DEM corruption отвергнут по SHA до удержания; явный retry и rapid atlas latest-only завершают нужной исходной картой; HTTP повтор только ожидаемый. Не обещаем исправлять чужой HTTP cache мгновенно.

390 resource paired test baseline→candidate 80 851 373→80 851 374 B sampled peak явно достижимых map/resource и nominal raster (разница 1 B catalog); summed RSS 841,29→658,41 MB, V8 backingStorage 67,69→66,94 MB. Candidate run дольше (39,70s vs31,23s) и включает два hot swap (warm, затем gen4 с исчезнувшим initial shell), поэтому это не строгая причинная оценка RSS. Обе ветки уложились в лимиты; после offscreen park geometry/ImageData=0, Canvas=4B, после CTX close bitmap refs=0, повтор точный. 0 map HTTP на swap+revisits, тот же data cursor, A/B и pool references. Short resource sweep coarse main6→worker6, fine9→9, cumulative load/decode elapsed 3467.5→2068.8ms (включает fetch, decode, scheduling, не CPU). Separate cold retired worker test все 3 ширины 64 assertions, actual latest retained URL/asset descriptor pin, same Canvas, 0 denied/external/page errors.

Independent unit: 6 313 069 assertions; 80 representative fixed/changing shapes, 6 080 008 disk pixels, exact all geometry arrays/alpha, park rebuild, 68 reused shapes; geometry/ImageData allocation counts одинаковы. Scheduler proof: priority, active motion one start lane, already-running two complete, stale queued demand retryable rather than permanent error. Geometry-only ABBA diagnostic (Node local, not browser FPS) p50 in ms:
- 280×247: Q228 2.67 / 4.32 → 1.88 / 1.94.
- 280×268: 3.15 / 3.14 → 1.73 / 1.70.
- 600×500: 13.42 / 12.02 → 8.23 / 7.86.

## Решение и воспроизведение

**GO research** для точного incremental geometry, verified worker coarse и measured short-pause warm retention. **NO-GO live IX**, **NO-GO «все лаги устранены»**: end-to-end p95 вариативен, сохраняется временная цена 21.23MB короткой паузы, fallback старый main decode может дёргаться, реальное устройство и длительная browser memory stability не проверены. Следующий шаг — повтор на изолированном мобильном устройстве/runner и более длительный trace при одинаковой нагрузке. Не менять модель или уменьшать settled качество ради timing.

Выполнить `bash docs/research/Q-234/run.sh /path/locked-runtime /tmp/new-q234 /path/actual-q228-stages`. Третий аргумент — actual Q228 stage folder `candidate` (cold+warm) и `gen4` (warm/day3/day4), воспроизводимые via Q228 run.sh/Q235 actual Q210 producer. Каждая staged edition пересобирается с новым descriptor SHA, проверяются source pin, exact code/data and package retention. В `motion.json.gz`, `resources.json.gz`, `grace.json.gz`, `assembly.json.gz`, `unit.json`, `settle-guard.json` сохраняются полные компактные evidence; `python -B docs/research/Q-234/verify.py` independent raw stats/data+hash verifier, с аргументами scratch work/source — полный actual inventory and exact records/rollups. Все файлы <900000B, большие исходные maps/data не дублируются. 
