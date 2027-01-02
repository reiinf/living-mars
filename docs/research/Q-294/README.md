# Q-294 · Изолированная проверка durable proof Actions без main/Pages

**LM-09, research-only.** Исходная редакция 3b27c3789f3ac2dff7d3596a6856e7c00f30c2fb. Продолжение Q287 — не повторная оптимизация producer, а законченный неактивный рецепт проверки существовавшей только в mock части: настоящий Actions immutable artifact upload, затем аутентифицированный download и повторная проверка SHA/содержимого. Следующая задача принимает его только после полного успешного завершения. Основные IX, часы, действующий live workflow, настройки Pages и main не изменены. В настоящем GitHub не создавались ветка, run или artifact.

## 1. Изоляция

GitHub [требует workflow_dispatch на default branch](https://docs.github.com/en/actions/how-tos/manage-workflow-runs/manually-run-a-workflow), а добавление нового файла туда вызвало бы действующий main push workflow. Поэтому пример shadow.example.yml активируется **только** в отдельной временной ветке mars-shadow/q294-<series> через push именно committed docs/research/Q-294/shadow-request.json. GitHub [выбирает workflow из event commit/ref](https://docs.github.com/en/actions/concepts/workflows-and-actions/workflows); [branch и path filters действуют вместе](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows). Нет schedule, pull_request, workflow_dispatch или main push trigger. Push с GITHUB_TOKEN другого workflow обычно [не вызывает новый workflow](https://docs.github.com/en/actions/how-tos/write-workflows/choose-when-workflows-run/trigger-a-workflow); нужен отдельно разрешённый push владельца/его авторизованного инструмента.

Read-only preflight перед push требует public reiinf/living-mars, default branch main, новый подтверждённый published base уже содержит Q294. Ровно один активный workflow checkpoint-pages.yml, SHA256 4842119ce5dbf0f8bb050f26c4fb505c9533347385518a5decbf360d7a16f500; его push branches=[main], собственный build branch guard. При новых workflow или изменении SHA — остановка, новый review. Main ref равен base, теневая ветка ещё не существует; Pages source workflow или другая branch, не shadow. Настройки не менять. Preflight не проверяет общий billing account budget: проверка бесплатного остатка/отсутствия платного расхода обязательна до отдельного разрешения push.

В каждом shadow run проверяются:

- Own repo/head repository, exact branch/ref/workflow path/ID, первая попытка, только push. Workflow ID получен из authenticated current run, не требуется регистрация на default branch.
- Shadow HEAD ровно текущий run SHA. Base — предок main и shadow SHA. Net diff строго два добавленных файла, workflow и request; **каждый промежуточный commit** подтверждается authenticated commit detail, линейная цепь без merge/revert/иных paths: первый commit добавляет ровно 2 файла, последующие изменяют ровно request, число изменений равно sequence≤8, конечный parent именно base. Новый workflow байт-в-байт равен committed example, в ветке ровно два workflow файла. Не меняются physics, active workflow или другие пути.
- Recorded main ref до/после; если main продвинули независимые работы, это фиксируется, а не приписывается shadow. Проверяем, что active main workflow не имеет запуска на текущий shadow SHA, Pages source не shadow. Не утверждаем невозможность любых внешних событий. Не менять source Pages и не force-push во время эксперимента.
- Standard Ubuntu 24.04 runner, pinned checkout/setup-node/upload-artifact, permissions contents/actions/pages **read only** (Pages только чтение publishing-source). Нет Pages artifact upload, deploy, id-token, contents/actions write. Не сливать shadow в main.

## 2. Что проверяется

derive-shadow.py закрепляет точный SHA опубликованного Q287 proof core (bd6d66cc...) и распаковщика (fc018232...). Сохранён отдельный строго проверяемый diff с новым workflow path/schema/artifact namespace/branch authority, тестовым compatEpoch и более узкими лимитами; physics, producer, independent daily replay, проверка SHA/содержимого и аутентифицированного lineage — именно Q287. Оба jobs проверяют source fork byte-for-byte; runtime code rewriting отсутствует. Производственный Q287 **не может принять** shadow proof в качестве prior (другая ветка, workflow path/ID, prefix имени, schema, trust code).

1. Build в актуальном UTC. Prior выбирается из ≤20 недавних successful completed first-attempt runs той же branch/series/workflow, совместимый ancestor + exact trust blobs. Только immutable metadata digest и ZIP проверяются до распаковки. Missing/expired/trust incompatibility допускают cold; повреждение/digest/timestamps — hard reject. Pages checkpoint для восстановления не читается. Все прежние целые дневные paths сохранены.
2. Runtime overlay — actual committed root runtime paths (.nojekyll, index/style, src, assets, data) с Git SHA, плюс exact proof checkpoints. Не копируются сотни MB research/NPZ/docs. Реальный браузер открывает обычный HTML entry point и сравнивает его с независимо проверенными anchors; после smoke — seal/inventory. Локальный site удаляется. Upload path только proof/, ни UI/site, ни будущих дат.
3. Pinned actions/upload-artifact v7.0.1 SHA 043fb46d1a93c77aae656e7c1c64a875d1fc6a0a грузит один sealed proof directory, имя living-mars-checkpoint-shadow-v1-<series>-<runId>, retention 3 суток, overwrite=false, archive=true. Job outputs от action дают artifact ID/digest, из build — независимые SHA proof/index и count.
4. **Вторая job: authenticated current-upload round trip ещё до общего run success.** Current run must be in_progress, выбор собственного artifact только по expected ID/name, list/detail metadata согласуются, digest совпадает отдельному output pinned action. ZIP download по разрешённому signed HTTPS redirect без Bearer token; строгие размер/SHA/whitelist, sealed proof SHA совпадает независимому предыдущему output. Проверены canonical identity, manifest, каждый daily path и bytes. Временная невидимость artifact API → 4 конечных попытки (без ожидания, затем 1/2/4 секунды); несовпадение metadata/foreign run/digest или временный API failure → hard reject, не искать другие bytes. Authenticated receipt в logs, не дополнительный artifact.
5. Current-run attestation принципиально не даёт ему eligibility prior. Только когда **весь workflow** completed success, другой будущий shadow push может его принять. Успешный skip без artifact пропускается; cancelled/failed/retried/foreign branch/workflow даже с существующим ZIP никогда не выбираются.

Официальные контракты: [REST Actions artifacts](https://docs.github.com/en/rest/actions/artifacts), [artifact digest и хранение](https://docs.github.com/en/actions/tutorials/store-and-share-data), [workflow syntax](https://docs.github.com/en/actions/reference/workflows-and-actions/workflow-syntax), [pinned upload-artifact inputs/outputs](https://github.com/actions/upload-artifact/blob/043fb46d1a93c77aae656e7c1c64a875d1fc6a0a/action.yml), [compare commits](https://docs.github.com/en/rest/commits/commits#compare-two-commits), [get commit](https://docs.github.com/en/rest/commits/commits#get-a-commit), [Git trees](https://docs.github.com/en/rest/git/trees#get-a-tree). Это описание и локально воспроизведённые контракты, **не** подтверждение actual new workflow/artifact.

## 3. Реальное испытание — только после отдельного разрешения

Read-only preflight из отдельного чистого checkout утверждённого published base, не пользовательского рабочего дерева:

    python3 -B docs/research/Q-294/derive-shadow.py --check
    node docs/research/Q-294/preflight.mjs . <new-series> <approved-main-commit>

GH_TOKEN — существующий разрешённый read-only token из безопасного окружения, не выводить/не вставлять в переписку и request. Код только читает git/API и не создаёт ветку. 

После отдельного scoped approval создать ровно отдельную branch mars-shadow/q294-<new-series> от утверждённого base, скопировать shadow.example.yml **без изменений** в .github/workflows/checkpoint-proof-shadow.yml, создать docs/research/Q-294/shadow-request.json по example, подставив base SHA и новый series. Только эти два новых файла, один commit, один push **не в main**. Последующие commits изменяют только request, ровно один commit/push после окончания предыдущего. Не merge, не force-push и не менять Pages source. Смотреть receipts обеих jobs.

| Sequence | operation / compatEpoch | Ожидаемая проверка |
|---:|---|---|
| 1 | seed / 1 | Новая серия: cold genesis + независимые daily bytes, actual upload, authenticated current round trip, success. |
| 2 | skip / 1 | Только policy/plan, успешный run без артефакта и симуляции. |
| 3 | append / 1 | После минимум следующего **модельного** дня (×30 ~48 минут между границами); пропустить seq2, восстановить только verified seq1, suffix >0. Слишком ранний запуск fail-closed без артефакта. |
| 4 | cancel-probe / 1 | Verified proof uploaded, затем 60 секунд окно для ручной отмены **этого shadow run**. Если владелец не отменил, job намеренно exit=1. Нет API cancel/write; roundtrip не идёт. ZIP может остаться на 3 дня, но run не eligible. |
| 5 | append / 1 | После следующей границы модельного дня: seq4 независимо от оставшегося ZIP игнорируется, resume seq3. |
| 6 | incompatible / 2 | Authentic previous seq5 epoch1 полностью аутентифицирован и canonical bytes проверены, затем отдельная **явная shadow policy epoch** несовместима, cold full rebuild. Не меняет IX или physics; несовместимая physical identity ранее проверена локально Q287. |
| 7 | append / 2 | После нового модельного дня warm suffix от seq6. |
| optional 8 | skip / 2 | Не создаёт новый artifact. |

Для минимального первого actual теста достаточно **1 и 3** без skip (sequence 2 operation append) после следующего модельного дня. Остальные probe только по отдельному согласованному ограниченному плану. Missing без удаления: отдельно разрешённая новая серия operation missing, epoch1, sequence1 → cold даже при artifacts другой серии; не создавать ещё ветку, если seed достаточно. Истёкшие/потерянные артефакты исключаются, append без compatible prior отклоняется до upload; production Q287 cold fallback отдельно проверен. Не удалять файлы/ветки/артефакты без отдельного разрешения.

## 4. Лимиты и бюджет

По актуальному официальному [GitHub Actions billing](https://docs.github.com/en/billing/concepts/product-billing/github-actions) standard hosted runners для public repositories free по compute, larger runners платны даже для public. Поэтому mandatory public repo и standard ubuntu-24.04, ни self-hosted, ни larger, ни платного сервиса. ≤8 линейных branch commits на серию, build timeout 12m, roundtrip 5m, cancel hold 60s, последовательная отдельная concurrency group, не schedule. Модельный горизонт shadow ≤2000 дней проверяется до расчёта; ZIP ≤4 MiB, decoded ≤32 MiB, ≤2001 daily paths. Pre-upload консервативная оценка ZIP (raw + 2% + 1KiB per file + 4KiB) ≤4 MiB; authenticated round trip дополнительно фактический размер ≤4 MiB. Retention ≤3 суток; максимум 8 × 4 MiB оценочной загрузки в серии (32 MiB), обычно намного меньше. Для минимальной пары seed/append верхняя оценка 8 MiB с retention 3 суток. Runtime tar/site ≤64 MiB, никакого Site artifact. 

Хранение artifacts/Packages **имеет общую квоту**; standard public compute бесплатно не означает гарантию $0 за storage в любом аккаунте. Репозиторный read-only token не показывает общий account bill/free headroom. **До любого будущего push** владелец должен проверить актуальный бесплатный остаток shared storage и подходящий hard-stop на платные метеры: [Billing budgets](https://docs.github.com/en/billing/how-tos/set-up-budgets), не полагаться на одни alerts, не менять budget самовольно. При неизвестной возможности нулевого дополнительного расхода — **не запускать**. Pre-upload estimate консервативна, actual ZIP size проверяется независимо затем; это не абсолютная гарантия платёжного сервиса. Настройки оплаты не изменялись, фактическое списание не инициировалось.

## 5. Локальная воспроизводимая проверка

Действительные Q285 fixture bytes day208, exact Q287 producer/daily replay, Node24.24.0, Playwright1.62.1, Chromium 151.0.7922.34 locked archive SHA 3cfc2bd00d1bafcf8a68dc74c9c92bb7150ddc8d26ade948a776316e1cec4f14. Mock authenticated API, actual locked Chromium bytes, ZIP packaging/extraction SHA, separate disposable local Git repository for policy, actual local UI. Нет real Actions artifact.

| mock series | model day | producer / independent replay steps | verified previous |
|---|---:|---:|---|
| seed A | 208 | 208 / 208 | none |
| skip success, append B | 259 | 51 / 51 | A, skip absent |
| cancel upload | 259 | 0 / 0 | B, current never accepted as prior |
| append C after cancellation | 289 | 30 / 30 | B not cancelled ZIP |
| incompatibility D | 319 | 319 / 319 | old epoch1 proof verified but intentionally not reused |
| append E epoch2 | 349 | 30 / 30 | D |

Все контрольные manifest SHA для 208/259/289 точно совпали с Q285; старые daily routes byte-for-byte. Локальные ZIP ~0.394–0.676 MB каждый, estimates ≤1.833 MB. Actual local UI day224, 380 exact files, 30,061,267 bytes (без research docs), static renderer, 3 exact sample comparisons, 1 checkpoint hit, без viewer full genesis replay, runtime site удалён. Bounded propagation retry 1/2/4s; exact current proof pin и roundtrip проверяют настоящие локальные bytes. Локальная Git fixture проверяет branch/base/sequence, no main changes, exact per-commit linear ancestry, hidden intermediate forbidden changes, immutable request, active run/source Pages separation.

**PASS 6222 assertions / 31 named rejects; 36 static workflow policy checks.** Независимая Q299 дополнительно проверила fork parity, own/previous artifact guards (44), current upload/digest/propagation/roundtrip selection (45), static read-only workflow; actual external run не запускала.

Reproduce:

    python3 -B derive-shadow.py --check
    python3 -B workflow-check.py
    export MARS_CHECKPOINT_CHROMIUM=/absolute/path/to/locked/chrome-headless-shell
    node verify.mjs

workflow-check.py — только local audit требует PyYAML. results.json и workflow-results.json содержат receipt, синтетические ID и API metadata, настоящие локальные расчётные bytes. **GO** для подготовленной ограниченной branch-only экспертизы с отдельным разрешением. **NO-GO** для запуска на GitHub сейчас, изменения active main/Pages, реальной публикации или утверждения actual upload/download до завершения именно shadow проверки. Переход на Q287 runtime после реального shadow success — отдельное решение и новая проверка, не автоматический merge.
