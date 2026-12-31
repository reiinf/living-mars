# Q-228 — адаптивная карта + ограниченные ресурсы + атомарная смена пакета

Исследовательская сборка LM-09. Не изменение IX, истории, скорости, набора исходных карт, корневой страницы или действующего GitHub Actions. Никаких deploy. Интегрированы не макеты, а проверенные upstream Q222 (exact/adaptive globe, Q217 single-frame safe atomic swap, wheel/drag lease) и Q223 (SHA/byte length verified asset Blob pools, ограниченная decode очередь, освобождение невидимых буферов и старых карт).

## Сборка

`integrate.py` применяет Q222 adaptive patch, затем Q223; единственный конфликт текстового якоря — coarse tile update: Q216 добавляет перед ним timing probe, который сохранён в Q228. Исходные Q222/Q223 не модифицированы. Для контроля поверх **того же Q222 adaptive** добавлена только read-only диагностика Q223, оригинальные политики загрузки/удержания не заменены. Обе ветки используют один и тот же immutable Q210 пакет, shared chunks/assets, время, код физики вычислен вне браузера. Все файлы descriptors заново хешируются с source pins. При смене пакета не перезапускается iframe, а совместимость shell/assets и lease проверяются до commit.

В Q228 намеренно сохранены ограничения Q223: 10 MiB/40 globe compressed files, atlas 4 MiB/9 files, CTX 8 MiB/28 LRU files; два globe decode task, один atlas task/latest-only очередь, два CTX tile task; до 8 coarse / 16 fine 1536² gray arrays, до двух regional atlas entries, до 12 CTX visible tiles. Для обычного IX не копируется RGBA base palette. Первоначальный неизменный descriptor привязан к пути SHA, bounded ≤768KiB; его pinned bytes сверяются до декодирования. Это защита согласованности с доверенными build/origin, не защита от скомпрометированного origin. При потере видимости через 1,2 с globe/atlas освобождают geometry/ImageData и backing canvas до 1×1 без изменения камеры/точки/данных; повторная отрисовка использует точный исходный слой. CTX закрывает bitmap и canvas при закрытии. Движение при high zoom может быть явным reduced preview до 280px edge, после остановки полный точный settled raster. В активном drag, при инверсном wheel и во время in-flight пакета обновление не заменяет состояние пользователя.

## Воспроизведение

Официальный locked runtime из `.github/checkpoints/install-runtime.sh` (Chrome151.0.7922.34, Node24.24.0, Playwright1.62.1); выполнить `bash docs/research/Q-228/run.sh /path/to/locked-runtime /tmp/new-q228`. Опциональный третий аргумент — каталог уже рассчитанных exact Q210 producer outputs (cold,warm,day3…day8), сами outputs повторно проверяются по SHA и manifest/record digests. Никаких сетевых браузерных запросов к настоящему сайту: preview local HTTP, deny solver modules, фиксированное UTC, 390×720/320×720 DPR2 mobile emulation и 1440×900 DPR1 desktop. `python -B docs/research/Q-228/verify.py` независимо проверяет архивные SHA/record digests, raw timings and reachable-byte sums; с аргументом actual scratch проверяет и полные inventories/rows/rollups. Большие неизменяемые данные не дублируются в git.

Результаты ниже — измерения на этом хосте, не оценка FPS или RAM любого мобильного устройства.

### Реальные ресурсы, короткий paired test

Все settled RGBA SHA256 + metadata в 6 high-zoom географических точках, слоях высот/тепла, low zoom, 6 local atlas modes, CTX with/without art/detail, повторном открытии и возврате после park равны побитово и своему Q222 control, и опубликованным независимым Q217 control Q223, во всех трёх ширинах. Не означает доказательство для всех возможных камер.

| CSS px | Пик явно достижимых map/resource и nominal raster bytes, MB control→Q228 | Пик summed RSS, MB | Пик V8 backingStorage, MB |
|---:|---:|---:|---:|
|390|128.32→80.85|859.39→839.16|87.42→77.70|
|320|122.69→75.80|855.52→830.05|97.32→75.74|
|1440|123.71→76.18|903.86→883.13|85.65→82.35|

Показанные nominal bytes — только явно удерживаемые blob/bitmap/typed array/raster allocations нашего кода. Summed RSS из `/proc` процессов Chrome может считать разделяемые страницы несколько раз; V8 backingStorage отличается от RSS, GPU и compositor отдельно. Ни одно число не является пределом всей памяти смартфона. Первичная sweep 15 HTTP / 3 389 140 B, атлас 9 HTTP / 2 737 362 B в обеих ветках. Горячий повтор и возврат из park — 0 map HTTP. CTX open/detail/close/reopen: 16→6 HTTP, 8 624 442→3 319 046 B. Источники и качество совпали. В benchmark origin отдаёт `no-store`, кэшируем проверенные Blob внутри приложения; реальный HTTP cache может пережить ошибочный ответ, при повторной ошибке SHA не допускает испорченный Blob, но мгновенное восстановление чужого CDN cache не гарантировано.

### Длинная проверка и SHA fault

Восемь реальных суточных Q210 producer windows от 2026-12-31 09:36:34 UTC до 2027-01-07 09:36:34 UTC (это локальные расчётные даты, не текущие публикации), 792/822/852/882/912/942/972/1002 exact frames и rollups. Все восемь record digests совпадают с Q223 archive; соседние поколения сохраняют 502…682 общих точных frame+rollup и 202…382 полных дней. В 390 px **60,47 с** одна persistent frame последовательно принимает семь daily editions, сохраняет точные A/B и genesis archive cursor, затем 12 no-op refresh. Сохраняются те же Canvas и pool references, после исчезновения первого retained shell не нужны повторные ассеты. 0 map HTTP на swap+revisits, 1 pinned asset catalog, пик явно reachable bytes 80,85MB; в контрольных точках после swap/revisit 33,80–58,15MB, конец 54,04MB. Измеренный sampled summed RSS достиг 963,12MB, пик V8 backingStorage 66,62MB. Это не доказательство отсутствия долгосрочного роста всего процесса: активный эксперимент длился минуту, не семь календарных дней; реальный телефон не измерялся.

Cold asset: намеренный same-length bit flip реального Hellas DEM, SHA отказ до сохранения, явный retry возвращает исходную карту, cold rapid atlas switches завершаются последней выбранной картой. 9 HTTP для 8 уникальных файлов (один ожидаемый повтор), peak decode и queue в пределах. Resource suite 1253 assertions, 945 HTTP/92 249 921 B, 0 denied/solver, контрольные пары все прошли. В первом длинном запуске harness попытался прочесть state ещё во время settle после seek; реальный Q222 motion lease корректно отказал. Дополнительная пауза перед capture/swap в harness, повтор только длинного прогона и fault test; код кандидата не менялся. Независимые cache unit: 133 checks и 7 tile checks, весь 40-file globe пул 8 912 548 B без вытеснения.

### Реальные spin/drag/settle, атомарные handoff

Сравнили именно два adaptive renderer (один алгоритм Q222, одна физика), поэтому это не повтор сравнения с медленным старым Q217. В каждой ширине 2,5 с actual spin и CDP touch/mouse drag при 100/184/799%, после остановки full-resolution Canvas. Все 21 пары settled SHA + metadata (3×7) совпали с парным Q222 control и отдельно с историческими Q222 pixel hashes; четырёхслойный impact overlay и geographic indicators совпадают. Во всех шести успешных swap прежние Canvas, state, A/B/journal/selection, scroll ≤2px, exact selected data, 15 запросов/316 715 B, 1 iframe; новое значение действительно выбирается из вновь доступного окна.

| CSS px | Zoom | p95 RAF gap control spin/drag, ms | Q228 spin/drag, ms |
|---:|---:|---:|---:|
|390|100%|33.4 / 33.3|33.3 / 33.2|
|390|184%|16.8 / 16.8|16.8 / 49.9|
|390|799%|16.8 / 33.3|33.4 / 50.0|
|320|100%|33.4 / 33.4|33.3 / 33.3|
|320|184%|16.8 / 33.3|16.8 / 50.0|
|320|799%|16.7 / 16.8|33.4 / 16.8|
|1440|100%|16.8 / 16.8|16.8 / 16.8|
|1440|184%|16.8 / 33.3|50.1 / 33.4|
|1440|799%|16.7 / 16.8|33.3 / 33.4|

Это одно измерение каждого режима на общей машине, не контролируемое hardware FPS. **Снижение retained references не бесплатно:** в части режимов p95 ухудшился против уже быстрого Q222, хотя самый медленный 799% candidate gap p95 =50ms и прежнее Q217 non-adaptive исследование давало существенно больше. В 390 px при 799% реальных draws 75/59→69/49 в 2,5s, draw median 13,1/19,6→14,2/27,2ms; 320 px drag сохранил gap p95, 1440 тоже наблюдалось ухудшение. В обеих 390px ветках high-zoom drag сделал два одинаковых дополнительных tile HTTP на 623016 B; другие high-zoom тесты — ноль map request. Не доказано, что причина только decode: SHA, GC, scheduling и shared runner также влияют. В motion suite sampled swap RSS 390 805.79→800.06MB, 320 792.97→819.97MB, 1440 838.83→977.28MB; даже при меньших явно достижимых ресурсах реальная RSS может расти. Снижение памяти и качества после settle независимы от этой variability.

Ошибки offline, pointer, descriptor, chunk, rollup, shell, injected paint, отсутствующий exact A/B, rollback pointer, active drag, in-flight drag/wheel, keyboard race отклоняются без переключения данных; active drag/fetch/wheel проверены на трёх ширинах, остальные faults desktop. Отдельная реальная проверка трёх ширин: wheel на входе swap → отказ по motion lease, после settle update проходит, исходный shell удаляется после retention, cold fine worker загружается из текущего retained edition, asset pin проходит SHA, тот же Canvas и 1 iframe. Motion suite 389 assertions / 786 HTTP, supplemental 64 assertions (21 per width + global deny), 0 denied/solver/external/page errors в этих полноценных контролируемых прогонах. Отдельные искусственные fault ответы намеренные, не production failures.

**Решение:** GO как research proof совместимости Q222+Q223, NO-GO для включения как действующего IX или заявления «на телефоне больше не тормозит». Нужно повторное paired profiling (особенно p95 184/799%, декодирование/GC, политика warm retention), более длительный stress на реальном мобильном устройстве и независимый deployment gate. Вся математика модели остаётся серверной/предвычисленной; исследовательские артефакты не подменяют текущий сайт.
