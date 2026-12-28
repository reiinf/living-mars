# Привязка компонентных результатов

Все четыре независимо завершённых компонента были проверены до интеграции. SHA-256 исходных архивов команды (это процесс разработки, не загружаемые приложением файлы):

- timed local model: d9bcaefcde938341c7af362458c5b868aefa32cd1ebcdfaef003ae93a7322b97
- browser consumer: 5ba79ffab816f7076aa80a6ecf7ff361b01bf061893c3d8dcfd3d9a03a5e1ffc
- static producer: 79cf4b31e7a4b989ccc9a6b52313b5169059ef51adb5f8ef8d448f9b5336ac0d
- independent thermal audit: 20f23feffbdeb291d534c67868c877d9080c45cc09de62f12c84d12f695693b0

Базовый public git commit 480cb8af97021f72783ec83c651c8dc3b34334a1. Для сохранения точности неизменённой траектории слит только конфликт двух опциональных API world.js: временной шаг и checkpoint несовместимы друг с другом; обычный вызов не изменён. Файл browser-source-manifest.sha256 фиксирует исходную до объединения редакцию клиента (поэтому его world.js отличается от окончательного). Самостоятельно в интеграции изменены только ожидание фактически отрисованного момента старого теста observation-window-browser.cjs, список публичных файлов неактивного примера Pages (добавлены GDD.md и package.json) и номер релиза пакета 0.9.20. Индекс с двумя реальными контрольными сроками пересобран из объединённого кода; тестовые будущие снимки не перенесены.

Итоговые идентификаторы:

- src/hydrology.js: d9e14f92c287728721fb2a7d48f3c75a255bf14d8fab94b119b6fc620be0aa48
- src/hydroclimate.js: 0b689904cc52d4b614ffb024cafff0db88d92d0f5ecd61ba043171c53f6c07a2
- src/world.js: d9abd665b11b0dacf0fcdd644d7b74325fe7f94887a3b02283fedf96eb3f6e0b
- world data raw: 8b0f7ed92293e302c4043274cfc7cd7d2d667757f5d4dbbe24f16b58eb96214b
- observation clock raw: 07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f
- checkpoint engine identity: e45d683bf23c9c71c48f7dc20c750ae25f0a53bae2ade6f3c8c03d092e143884
- Chromium151 math fingerprint: 43842f7cbfce2fb4e4277d9931eaa27fc7ae36636c10dbf29fdacc96dcd36f84
- actual bootstrap index: ba83666f9d723cfed7d0138ce8fb8677d639912af41d56f4afa7d14ff53ce861

Подробные конечные хэши каждого файла перечислены в итоговом SHA256SUMS.
