# Q222 — быстрый глобус + однокадровая смена готовых данных, интеграция LM-09

**GO: локальный исследовательский кандидат, NO-GO: включение основного сайта/IX/действующего workflow.** Q222 соединяет Q216 (точная оптимизация CPU-raster и явно обозначенная временная движущаяся детализация) и Q217 (один существующий Canvas/iframe, атомарное переключение проверенных данных) на **полном фактическом** Q210 Pages-артефакте. Это не новый физический движок, не изменение текущей скорости мира, не мобильный бэкенд. Корневой сайт сохраняется побайтно.

## Интеграция и дополнительные защиты

- Исходные Q210 stores с immutable manifests, 3 удерживаемыми редакциями и одним shared asset/chunk pool. В каждую редакцию помещается идентичная оболочка Q217 + Q216 patch; `release.json` и pointer перехешируются. Baseline для сравнения — **тоже single-frame Q217**, только с исходным renderer и одинаковыми метками профиля Q216 `baseline`. Поэтому сравнение меняет ровно `src/globe.js`, не количество iframe, карту или набор данных. Статический verifier проверяет это по всем общим редакциям.
- Q216 exact kernel сохраняет арифметику bilinear, mirror geometry, координаты, слой, источники и порядок индексов. Adaptive контроллер работает только при zoom>150% и только во время движения; временный экранный edge 280–520/600px определяется измеренным frame budget. Видимая подпись сообщает о быстром просмотре. После остановки исходный полный settled размер и все пиксели восстанавливаются точно. Исходные MDIM/Viking и физические кадры не заменяются.
- Q217 проверяет новую редакцию полностью (тот же non-data shell, assets, identity, exact frame, rollups, journal, A/B). Переключение указателя reader синхронное, без второго renderer. Во время чтения пользовательские действия остаются доступны. На новом содержимом интерфейса не создаются физические данные и не интерполируется состояние.
- Интеграционный guard: captureCamera считает не только текущий pointer/goal, но и **незавершённое non-spin motion hold** после wheel или отпущенного drag. Моментальный refresh при ещё движущейся детализации отказывается от передачи, чтобы не смешать старую preview-геометрию с новым пакетом. При непрерывном разрешённом вращении yaw может меняться как прежде. Lease Q211 дополнительно учитывает wheel-события: изменение масштаба и обратный wheel не могут скрыть факт вмешательства в ходе проверки. Это подтверждается actual active pointer, drag и inverse-wheel race на всех 3 ширинах. Отказ не отменяет действие пользователя и не повреждает старую запись. После остановки можно повторить проверку. Политика по modal/fullscreen, курсору, сравнению и воспроизведению Q217 сохранена.
- Ленивая 12K-детализация при старом URL iframe (даже после выбытия исходного HTML из retained) продолжает работать через общий pool и URL текущего удерживаемого worker. Отдельный cold-worker тест проверяет, что worker впервые запрашивается из новой редакции, не из исчезнувшей старой.

## Воспроизводимый полный артефакт

Точный публичный source commit `56c34e324d7e97368d37b86c527acb4a57a7387c` tree `8c54c3d39a40ed98bc221eb9ac122703a3136638`; все 5040 Git leaves, 87 assets и 400139877 исходных байт. Как Q217, в scratch пришлось подставить два публичных exact peer-review blobs (локальные версии отличались); **никакие локальные исходники не переписывались**. `prepare-base.py` Q217 с exact `--blobs` восстанавливает их по SHA. Legacy root отдельно проверен настоящим Chromium на pinned Q21 day169, full tip и 2 независимых кадра равны исходному replay. Legacy root **остаётся** прежним и может использовать существующую физику; отсутствие solver относится исключительно к изолированному preview `/living-mars/preview/lm09-full/`.

Четыре действительных locked Chromium расчёта Q210 из публичного Q21 tip day169 (локальная модель расписания, не публикация будущего): 792/822/852/882 frames + exact Q204 rollups. Общие 502/532/562 записи и все предшествующие архивные дни сохраняются. Кандидаты используют тот же набор chunk bytes, что Q210; `release-evidence.json.gz` хранит хеш каждого frame и rollup, а `verify.py` сравнивает со всеми Q210 record hashes. Фактические stage дополнительно читаются заново. Полный baseline/adaptive build размещён только в scratch, больших карт и данных в Q222 нет. Direct append Q217 с Q222 patch и проверенным shell воспроизводит те же immutable IDs и точные байты, старый набор не изменяется; локальный mirror restore проверяет каждый payload и pointer/lease, без remote deploy.

## Browser QA и измерения

Locked Chrome **151.0.7922.34**, Playwright 1.62.1, Node 24.24.0, реальные браузерные процессы на общем host. Desktop 1440×900 DPR1; 390×720/320×720 DPR2 с touch emulation. Это **не настоящий телефон**. В режиме сравнения полный Q210 preview, обе ветви single-frame; отдельно одинаковая фотографическая карта, 100/184/799%, spin/drag по 2,5s, реальный mouse/touch ввод, same fixed observation moment и сброс камеры. Профиль включает setup+geometry, raster, UI и blit; p95 rAF не следует путать с redraw FPS. После движения восстанавливается точный полный растр, SHA-256 всех RGBA байт совпадает в baseline/adaptive. Отдельно четыре настоящих слоя (world/elevation/thermal/environment) при точном фокусе искусственного кратера на 1280%: canvas SHA и map metadata совпадают. Сетевой сервер ограничивает выдачу preview, запрещает engine/checkpoint/source physics пути. Нулевые denied/external и browser errors обязательны.

После motion тестов проверены реальные UI controls: выбранные регион/слой/поле, pin, карта, стабильный список journal, точная A/B пара, сводки, диапазон поверхности, глубина, скорость, раскрытые панели, состояние местного атласа, scroll ±2px. Раздельно tested active drag при refresh, real drag race после начала получения candidate chunk и real inverse wheel race; старый reader/edition остаётся, новая камера не сбрасывается, DOM и Canvas те же. При успешном refresh после остановки сверяются точное содержимое Canvas (тот же архивный кадр), карта/состояние/UI и факт `maxFrames=1`. Затем загружается новый будущий кадр только из нового пакета. Desktop дополнительно повторяет offline/bad pointer/descriptor/corrupt chunk/absent rollup/other shell/paint rollback/missing A/B/interaction race/rollback/retention. Callback-инъекция обычного wheel обработчика прямо перед actual q217Swap отдельно доказывает busy-guard на не завершившемся `motionUntil`; это управляемый граничный тест, не утверждение, что пользователь может нажать refresh одновременно с удерживаемым пальцем.

| CSS px / зум | rAF p95 spin/drag baseline → adaptive, мс | draw p95 spin/drag baseline → adaptive, мс | median edge adaptive spin/drag |
|---|---|---|---|
| 390 / 100% | 16.8/33.4 → 16.8/16.8 | 31.6/35.4 → 28.3/22.7 | 712/520 |
| 390 / 184% | 83.3/100.0 → 16.8/16.8 | 69.0/133.8 → 38.6/23.4 | 344/280 |
| 390 / 799% | 83.3/83.4 → 16.8/16.8 | 69.2/112.0 → 24.3/28.0 | 280/280 |
| 320 / 100% | 16.8/50.0 → 16.8/16.8 | 27.5/44.7 → 33.2/26.8 | 592/520 |
| 320 / 184% | 66.8/100.1 → 16.8/33.3 | 58.5/113.4 → 22.0/64.9 | 304/280 |
| 320 / 799% | 66.6/83.4 → 33.3/33.3 | 49.0/90.3 → 31.9/42.4 | 280/280 |
| 1440 / 100% | 16.8/33.4 → 16.8/16.8 | 33.9/55.4 → 39.0/20.3 | 703/600 |
| 1440 / 184% | 83.3/83.5 → 16.8/16.7 | 61.9/93.0 → 21.1/24.1 | 344/280 |
| 1440 / 799% | 66.6/83.4 → 16.8/16.7 | 51.4/89.8 → 12.4/18.8 | 304/280 |

| CSS px | renderer | RSS before → peak, MB | V8 backing before → peak, MB | refresh, мс |
|---|---|---|---|---|
| 390 | baseline | 809.1 → 817.6 | 77.6 → 83.6 | 272 |
| 390 | adaptive | 816.5 → 825.0 | 92.9 → 97.6 | 222 |
| 320 | baseline | 799.5 → 806.9 | 71.8 → 77.8 | 519 |
| 320 | adaptive | 804.9 → 812.3 | 86.9 → 90.0 | 187 |
| 1440 | baseline | 858.5 → 860.4 | 79.3 → 82.2 | 207 |
| 1440 | adaptive | 864.9 → 870.4 | 93.1 → 97.8 | 275 |

**389 browser assertions**, 783 HTTP requests, ноль denied, все 6 сессий `maxFrames=1`, тот же Canvas, тот же exact архивный кадр и **идентичные** RGBA/metadata до и после refresh. Точные 21 пары baseline/adaptive stationary canvas+metadata (`3 ширины × 7 снимков`) совпали. Все переключения 15 запросов / 316332 B. При 390/799% за окно 2,5s 51/26 spin/drag отрисовок baseline → 68/67 adaptive; при 320/799% 56/26→68/61. Фактический p95 rAF улучшен на всех 6 парах high zoom; это единичные показатели разделяемого хоста, не гарантия FPS. Пик V8 backing на adaptive **выше**, память не решена этим патчем. На мобильных размерах 390/320 при зуме 799% временный median edge 280, полный размер после остановки 712×628/592×566, без нового уменьшения settled. Повторный desktop adaptive run после намеренного уточнения QA: первая попытка omitted-A/B race была заблокирована ещё до запроса из-за активного motion hold после быстрых seek; в итоговом тесте wait settled и строго проверено, что отказ missing A/B связан с точным кадром, не с busy.

Дополнительный `settle-guard.cjs`: **55 assertions**, 286 actual HTTP payload requests, ноль denied; все 3 ширины. Контролируемый wheel перед q217Swap действительно отклонил refresh, после settle update проходит, Canvas сохраняется. После двух дальнейших поколений и удаления original shell впервые стартует fine worker по URL нового удерживаемого каталога, не из старого.

Артефакт 433,203/433,210 MB baseline/adaptive (preview33,051/33,058 MB; четвёртая редакция с 3 retained 34,835 MB). Все 5784 overlapping archive record checks (Q210 rows counted across both candidates+later) точны. Direct append/recovery: **12 assertions**, четыре direct append совпали с переводом Q210, remote mirror 2 редакции 4 624 200 B / 195 объектов, проверка SHA/lease, stale lease/foreign shell/corrupt chunk/changed pointer отвергнуты без output.

**8266 независимых статических проверок архивов PASS; 14071 с полным scratch stage** (все физические записи, descriptors и legacy Git proof заново прочитаны).


**Ограничения**: одна серия на режим/ширину, shared CPU и software renderer; измерения не обещают FPS/энергоэффективности конкретного телефона. RSS — сумма VmRSS Chrome процессов; shared pages могут считаться несколько раз. V8 backingStorage — не общая RAM GPU/мобильного браузера. Эта серия сначала загружает все 4 слоя и высокодетальные карты, поэтому её RSS нельзя сравнивать напрямую с предыдущим low-zoom Q217. Временная детализация adaptive снижает время кадра, не обязательно память: settled map/atlas остаются в кэше. Следующий шаг Q223 отдельно изучает cache/renderer; сочетание с ним требует отдельной проверки. Production workflow/CDN, реальный телефон, длительный memory pressure, пользовательская доступность не проверены. Если shell/assets меняются, автоматический data-only переход отвергается; нужна отдельная ручная перезагрузка. IX, существующий root и активный GitHub Actions не изменены.

## Повторение

`python -B docs/research/Q-222/verify.py` проверяет компактное доказательство, точные Q210 хеши, raw browser timing counters, все parity и guards. `python -B docs/research/Q-222/verify.py <WORK>` повторно читает actual full candidate roots, descriptors и каждый кадр/rollup. Полный эксперимент: сначала exact base `python -B docs/research/Q-217/prepare-base.py <PINNED_GIT_CHECKOUT> <NEW_BASE>` (или `--blobs <DIRECTORY>` с exact public SHA-named file), затем `bash docs/research/Q-222/run.sh <LOCKED_RUNTIME> <NEW_WORK> <EXACT_BASE>`. Locked runtime — существующий `.github/checkpoints/install-runtime.sh`. Код `integrate.py`, `browser.cjs`, `settle-guard.cjs`, `append-proof.py`, `archive-evidence.py` делает только приватный scratch; повторные доказательства сохраняются в scratch. Ни один скрипт не деплоит Pages и не меняет живой сайт.
