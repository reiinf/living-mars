# Q-310 · Изолированный staging основного сайта: точные старые URL, готовый observer и rollback

**Research only / local disposable site.** Не меняет IX, текущие Pages, workflow или root. Продолжение Q300/Q307/Q308/Q309. Не публикует данные ни во внешний сервис, ни в Git. Цель: проверить цепочку от неизменяемого ранее доступного сайта до нового наблюдателя так, чтобы сбой новой поставки не уничтожил существующий сайт.

## Старое основание и бюджет

Точное дерево HEAD `d2040ae6da47ac5e7ebac74bd1bee737a50ab243`, allowlist **действующего** `.github/checkpoints/site.mjs`. Стадия экспортируется через Git archive, не из грязной рабочей копии. Реальный HTTPS index старого сайта, 02.01.2027 05:17:58.110 UTC, lastCompletedDay224, sparse shards 0/128/224; SHA256 `8fe28455344e2669d817d860cc659c6758bddc4b59d7ebc23a2ba7efc9a476ea`. Это отдельный наблюдённый публичный индекс, не доверенный raw архив Q309 shadow append day225. Все три реально скачанных shard сверены с размером и SHA из exact index. Полное сравнение с Git blob SHA и независимой действующей checkInventory: **7482 файла, 576 298 854 B**, включая все старые научные файлы в public allowlist. Полный HTTPS обход всех старых URL не утверждается; точное воспроизведение из HEAD + наблюдённые generated checkpoint bytes.

| Локальная полная стадия | Файлы | Декодированные байты |
|---|---:|---:|
| Старый root | 7482 | 576298854 |
| Q308 A первоначальный, один immutable release | 7647 | 582411502 |
| Q308 A/B перед hardening timeout | 7726 | 585292986 |
| Q308 A/B с 12s worker timeout | 7726 | 585294676 |
| Q309 A/B 05:24 → Q308 hardened, полный root | 7725 | 585255369 |

У hardened стадии запас до порога 720 MB 134705324 B; до 900 MB 314705324 B. Q300 политика: размер >=720000000 B нужен отдельный пересмотр; >900000000 B отказ; точные несжатые физические байты стадии, не ZIP, gzip или стоимость запроса браузера. Все старые 7481 не-root-index paths побайтно неизменны, старый index дублируется ровно один раз как `legacy-index.html` (тот же уровень относительных URL). Никаких удалений старых NPZ, данных, карт или документов. Root stage только заменяет index на относительную навигацию в `docs/research/Q-308/view/`; URL меняется, это сознательная локальная проверка cutover, не утверждение что root адрес можно оставить визуально неизменным с HTML base. Старые карты, CSS, JS и sparse fallback не меняются. Старое издание остаётся целой generation, новый candidate добавляет только явные Q295 ed/pool, Q308 shell и legacy-index. Объекты общего pool не дублируются между двумя retained editions; сырые Q309 solver shards, ZIP, полный Q196 snapshot и raw proofs **не попадают в новый overlay**. Старые доказательства, уже находящиеся в committed public tree, остаются по прежним URL.

## Связывание кандидата

`candidate.py` допускает только заранее заданные внешние SHA pointer receipts и shell inventory pin, проверяет release.json по content-addressed SHA, каждый descriptor leaf, точный transport literal SHA, физическую identity/source commit/projection digest и все файловые SHA, размеры и пути общего pool. Не импортирует все случайные файлы из producer. Ссылки, traversal, неподдерживаемые типы файлов, изменение старого URL, отсутствие старого index alias отвергаются. Immutable release не пересоздаётся поверх старого. Физическая identity одинакова для двух Q308 reference, sourceCommit каждого записан отдельно (A старый f971…, B d204…); это не утверждение что reference timeline A/B на 04:37 равна Q309.

`build-runtime.sh` — отдельный адаптер точного producer receipt Q309: сверяет SHA самого receipt и Q196 snapshot manifest, строит Q204 rollup, Q274 exact projection, Q269 series, Q281 pack, Q286 repack, Q295 shared pool, Q308 prime worker. Выход chain.json связывает producer/manifest/raw proof SHA, rollup pin, projection rows, уникальный release ID и pointer SHA. A и B строились независимо, затем совмещались только после проверки content-addressed bytes каждого общего объекта, не просто склеиванием каталогов. Оба исходных Q309 receipt имеют controlled-UTC даты 02/03.01 **05:24**, отдельно от reference 04:37. A 3456 projected rows, receipt SHA3847a7e7…, presentation e22e87df…, rollup cd7270ec…; B 3486 rows, receipt705ba781…, presentation bbb9f4bc…, rollup e4c96482…. Два финальных workers содержат 12s timeout. Точные цепочки: producer-A-chain.json и producer-B-chain.json. У raw receipt и presentation есть отдельный контракт Q309; pointer pin не способ доказать подлинность скомпрометированного origin.

## Атомарное переключение на локальном FS

1. Скопировать неизменяемое старое дерево в отдельную новую candidate generation, никакого hardlink или symlink. Каждый overlay leaf в явном allowlist, по внешнему SHA. Проверить полный состав и размер, fsync каждого файла и каталогов. Сбой удаляет только disposable незавершённый candidate, не old.
2. Перед сменой pointer убедиться, что controlled UTC внутри coverage и браузер **реально открыл проверенную карту**, текущий frame не позже тестовых часов. Проверить root → Q308 navigation, точный legacy path. Для Q309 дополнительно проверяется совпадение controlled currentModelMs/UTC с самим producer receipt, не просто ближайшая строка.
3. Хранить в отдельном каталоге seal manifest с полным digest инвентаря, receipt и HEAD; сам manifest вне сайта. Новый site immutable по контракту, seal directory content-addressed, полный verify_generation повторно читает все файлы. Сериализация local writers через flock.
4. Pointer записывается отдельным временным файлом, fsync, atomic os.replace, fsync parent. До replace сбой оставляет old. После replace, в том числе ошибка fsync, считываем фактически видимый pointer и валидируем generation. При повторном успехе fsync возвращаем `committed-after-reconcile`. При постоянном отказе fsync возвращаем `durability-uncertain-new-visible`, **не утверждаем устойчивость к выключению питания** и не пытаемся вслепую повторить запись/rollback. Старый pointer всегда может быть восстановлен локально только после полной валидации. Неизвестный pointer вызывает отдельный stop. Сбой candidate receipt/файлов/браузера до cutover сохраняет old.
5. Полная immutable stage готова и проверена до любого изменения pointer. Ни атомарность GitHub Pages/CDN, ни remote CAS, ни поведение открытой старой вкладки при реальном смешанном deploy здесь не доказаны. Они требуют отдельного remote read-only проверки после разрешённого pilot publish. Реальный power-loss не моделировался, тесты fsync ambiguity и локальной файловой семантики; локальный pointer не механизм публикации Pages.

## Результаты

`test_stage.py`: 30 checks. Пороги 719999999/720000000/900000000/900000001; future/expired gate; failure на overlay write, before/after sealing, corrupt candidate/manifest, path traversal, hardlink, symlink, old asset mutation, missing legacy index. Failure before replace → old; failure after replace/after directory fsync → reconciled new; постоянная ошибка directory fsync → uncertainty, но новый видимый pointer проверен; rollback → exact old.

Три full-root Chromium прогона reference: первоначальный A (контролируемый UTC 02.01 06:35) 19 запросов, 0 ошибок; пара A/B на 03.01 05:30 (до и после 12s timeout hardening) по 17 запросов, 0 ошибок, браузер отображал точный новый frame, доступен точный legacy-index. В каждом full-site опыт с отказом перед replace оставлял old, после replace подтверждался новый, затем выполнялся rollback. Изначальный old pointer `7f727a6e…` полностью восстановлен. Raw proof в отдельном каталоге не проходил через UI.

**Полная отдельная цепочка Q309 05:24 → Q308 → root PASS** (producer-stage.json): 7725 файлов /585255369 B, 7481 старых не-root страниц точны, legacy alias точен. Reserve до review 134744631 B, до stop 314744631 B. Exact Q309-B контролируемый 03.01 05:24: UTC=1798953840000, modelMs=1820261156595, именно они отрисованы fresh Chromium, 20 запросов и 0 ошибок. Old/new pointer full fault/reconcile/rollback повторился. Оба hardened immutable releases производного runtime имеют исходный commit d204…; одна и та же identity. Enhanced semantic gate после staging повторно проверил именно sealed bytes обоих release boot, точные snapshot/rollup manifests, coverage end и projected rows 3456/3486, hashed pool names, complete stage hash и final rollback (producer-boot-lineage.json, sealed-postcheck.json). Это дополнительные проверки тех же байтов, не отдельное физическое моделирование. Реальный неудачный запуск сборки A с уже существующим immutable release (повторная попытка без перезаписи дала ENOTEMPTY) не создал новый pointer; попытка staging с отсутствующим новым pointer receipt завершилась fallbackVerified=7482, 576298854 B (actual-missing-candidate-fallback.json). Старый сайт сохранён; независимая QA ранее сравнила 15208 файлов старого/reference pair и exact rollback.

## Воспроизведение

Локальный проверенный HEAD, Node24.24.0, Playwright1.62.1, Chrome for Testing151.0.7922.34. Подготовить exact canonical index + 3 sparse shards по pins из JSON и trusted Q309 producer receipts (не подменять позже изменившимся HTTP index). Не передавать выданные подписанные URL.

```
python -B docs/research/Q-310/test_stage.py
BROWSER_EXECUTABLE=/path/chrome NODE_PATH=/path/node_modules \
  bash docs/research/Q-310/build-runtime.sh REPO Q309_EDITION RECEIPT_SHA FRESH_WORK SITE ESBUILD
python -B docs/research/Q-310/actual.py --help
```

Второй Q309 runtime строить в отдельном site, затем объединять исключительно совпадающие byte pins общего pool, используя verify_release. `actual.py` требует новый внешний временный путь и точные pointer/shell/producer chain pins, отдельный controlled UTC для исследовательского запуска и браузерный smoke. `smoke.cjs` запускает локальный сервер, блокирует сетевые обращения вне него; renderer загружает реальные файлы стадии. Результаты и цепочки рядом, полные повторяемые runtime/generations остаются временными, не дублируются в Git.

**GO:** локальная проверенная staging/rollback интеграция. **NO-GO production:** пока не подтверждены долговечное retained storage Q307/Q311, доверенная chain и действительная контрольная публикация, механизм публикации/rollback Pages и пользовательская политика старых минут. Не меняем root/workflow на каноническом сайте.
