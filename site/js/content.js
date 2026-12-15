// Тексты сайта на двух языках. Статус новизны — по проверке arXiv, поиска в сети и Skydex 14 декабря 2026.
const GH = "https://github.com/VladimirMoor/Astro/blob/main/";
window.CONTENT = {
  hero: {
    title: { ru: "Независимые исследования <span>по открытым данным</span>", en: "Independent research <span>with open data</span>" },
    sub: {
      ru: "Kepler, TESS, Gaia DR4, SDSS, eROSITA. Один человек и ИИ-ассистент ищут то, что могли пропустить: скрытые планеты и звёзды, структуру межзвёздной пыли размером с Солнечную систему, следы тёмной материи. Код, данные и отрицательные результаты лежат рядом с находками.",
      en: "Kepler, TESS, Gaia DR4, SDSS, eROSITA. One person and an AI assistant look for what may have been missed: hidden planets and stars, Solar-System-sized structure in interstellar dust, traces of dark matter. Code, data and negative results sit next to the findings.",
    },
    stats: [
      { v: "632 000", l: { ru: "звёзд с трендами блеска Gaia DR4: 7 облаков и контроль", en: "stars with Gaia DR4 brightness trends: 7 clouds and a control" } },
      { v: "~700", l: { ru: "объектов Kepler: время каждого транзита и затмения", en: "Kepler objects timed transit by transit" } },
      { v: "128", l: { ru: "объектов ниже последовательности белых карликов в DR4", en: "objects below the white-dwarf sequence in DR4" } },
      { v: "114 643", l: { ru: "галактики SDSS разбиты на ячейки Вороного", en: "SDSS galaxies split into Voronoi cells" } },
    ],
    hint: { ru: "листайте вниз", en: "scroll down" },
  },
  nav: [
    ["dust", { ru: "Пыль", en: "Dust" }],
    ["kepler603", { ru: "Kepler-603", en: "Kepler-603" }],
    ["triples", { ru: "Тройные звёзды", en: "Triples" }],
    ["kepler74", { ru: "Kepler-74", en: "Kepler-74" }],
    ["gaia", { ru: "Gaia DR4", en: "Gaia DR4" }],
    ["mirror", { ru: "Зеркальные звёзды", en: "Mirror stars" }],
    ["web", { ru: "Паутина", en: "Cosmic web" }],
    ["null", { ru: "Без находок", en: "Null results" }],
  ],
  status: {
    new: { ru: "новое", en: "new" },
    partial: { ru: "частично известно", en: "partly known" },
    disputed: { ru: "есть противоречие", en: "in tension" },
    null: { ru: "отрицательный результат", en: "null result" },
    candidate: { ru: "кандидат", en: "candidate" },
  },
  sections: [
    {
      id: "dust",
      kicker: { ru: "Gaia DR4 · межзвёздная пыль · декабрь 2026", en: "Gaia DR4 · interstellar dust · December 2026" },
      title: { ru: "Пыль в облаках неоднородна на масштабах Солнечной системы", en: "Dust in molecular clouds is clumpy on Solar-System scales" },
      status: [["new", { ru: "работ с таким методом не найдено (arXiv, поиск в сети, Skydex); ADS ещё не проверен", en: "no work using this method found (arXiv, web, Skydex); ADS not yet checked" }]],
      lead: {
        ru: "Звёзды за тёмными облаками за 5,5 года наблюдений Gaia медленно тускнеют или ярчают на тысячные доли звёздной величины. Чем плотнее облако и чем дальше успел сместиться луч зрения сквозь него, тем сильнее этот эффект.",
        en: "Over the 5.5 years of Gaia observations, stars behind dark clouds slowly fade or brighten by thousandths of a magnitude. The denser the cloud, and the further the line of sight has moved through it, the stronger the effect.",
      },
      body: {
        ru: [
          "Звезда и облако движутся друг относительно друга. За 5,5 года луч зрения от звезды к нам проходит в облаке путь <b>от 2 до 30 астрономических единиц</b> — это размер орбит планет. Если пыль на таких масштабах однородна, блеск звезды не меняется. Если в ней есть сгустки, звезда медленно меняет яркость.",
          "Мы взяли <b>эпохальную фотометрию Gaia DR4</b> (каждое отдельное наблюдение каждой звезды) для семи облаков: Змееносца, Тельца, Южной Короны, Волка, Хамелеона, Персея и Ориона A. Для каждой из ~560 000 звёзд посчитан долгий тренд блеска. Плюс контрольное поле у южного полюса Галактики, где пыли нет.",
          "<b>Почему это не сбой прибора.</b> Одни звёзды тускнеют, другие ярчают, а общий дрейф калибровки сдвигал бы всех в одну сторону. У соседних звёзд тренды не похожи. Эффект одинаков у ярких и слабых звёзд, у гигантов и карликов. Звёзды за облаком сравнивали с парами без пыли того же блеска и того же наблюдаемого цвета — тренды за облаком в 1,2–3 раза сильнее. А в контрольном поле, где пыли нет, ничего этого нет: ни роста со смещением луча, ни разницы в парах.",
          "<b>Масштаб и закон.</b> Количество пыли на луче меняется на ~0,3% при смещении на 15–20 а.е. Разброс растёт как Δx<sup>β</sup>. Наклоны трендов за 5,5 года дают <b>β = 0,38 ± 0,02</b>, расхождение блеска внутри каждой звезды (ниже) — <b>0,44 ± 0,01</b>. Итог с поправкой по тесту на искусственной пыли — <b>β = 0,42 ± 0,05</b>: близко к закону газа HI на масштабах а.е. (0,375), надёжно ниже колмогоровского (5/6). Если подменить движение облака неправильным, рост пропадает: сигнал привязан именно к движению звезды относительно облака. Проверка по независимой трёхмерной карте пыли (Edenhofer et al. 2024) подтверждает рост (β = 0,42 ± 0,02 тем же способом наклонов), и почти вся пыль на этих лучах (~88%) сидит в самом облаке. Продолжение вверх даёт ~4–5% колебаний на 0,1 пк, обычную величину: похоже на один неглубокий спектр от 0,1 пк до ~10 а.е. Пыль, меняющая блеск, движется вместе с облаком: если считать её неподвижной относительно Солнца, согласие резко ухудшается. Разницы между движением звезды вдоль и поперёк магнитного поля (направление по поляризации Planck) нет — меньше 20%. В полупрозрачных тучах Большой Медведицы без звёздообразования сигнал тот же: во всех восьми облаках колебания составляют 0,3–0,6% от поглощения на 15 а.е. Искали и годичный параллакс пылевого экрана. Gaia обходит Солнце, поэтому через полгода луч должен смещаться в облаке дальше, чем через год. Полугодовая «пила» в данных есть, но половина её — калибровка Gaia, зависящая от цвета (угол сканирования повторяется каждые полгода). После её вычитания остаток совпадает с предсказанием для пыли, но значим только на 1,6σ: параллакс пыли пока не доказан.",
          "<b>Цвет подтверждает пыль.</b> Пыль ослабляет синий свет сильнее красного, поэтому за облаком блеск в синей полосе Gaia (BP) должен меняться примерно в 1,34 раза сильнее, чем в G, а в красной (RP) — в 0,75 раза. По одной звезде цвет не измерить, но по стопке из ~23 000 пар он измерен: <b>1,28 ± 0,08 и 0,69 ± 0,04</b>. Это совпадает с пылью. «Серый» сбой, одинаковый во всех полосах, исключён. У звёзд без пыли тренды другого цвета.",
          "<b>Оговорки.</b> Цвет измерен для стопки, а не для отдельных звёзд. Он исключает сбой без цвета и холодные пятна на звёздах. Горячие факелы (яркие области на звезде) по цвету близки к пыли, поэтому их проверили отдельно: если сравнивать с парами той же истинной температуры и той же короткой «дрожи» блеска, избыток не уменьшается, а у самых спокойных звёзд он полный. Значит, это не активность звёзд. Против переменности звёзд главные доводы — рост со смещением луча и тест пар. Покраснение E(BP−RP) взято из самой Gaia, без независимой карты пыли. Эпохальная фотометрия BP/RP в DR4 получила отдельную поправку калибровки; для звёзд одного блеска и цвета она одинакова и в тесте пар вычитается. Уровень трендов без пыли различается от поля к полю (0,2–0,5 ммаг/год), поэтому сравнивается только рост внутри каждого поля. <b>Открытый вопрос.</b> В Волке и Хамелеоне изменения растут со временем сильнее, чем позволяет сдвиг луча. В Змееносце то же есть только у немногих звёзд с очень сильными изменениями. По предварительной карте это волокно Lupus 1 и облако Cha I. Так выглядела бы пыль, которая сама перестраивается со скоростью 10–40 км/с. Сбой калибровки, соседние звёзды в окне Gaia, перспектива и разброс движений облака как причины проверены и исключены.",
        ],
        en: [
          "A star and a cloud move relative to each other. In 5.5 years the line of sight from the star to us sweeps <b>2 to 30 astronomical units</b> through the cloud — the size of planetary orbits. If dust is smooth on such scales, the star's brightness stays constant. If it is clumpy, the star slowly changes.",
          "We used <b>Gaia DR4 epoch photometry</b> (every single observation of every star) for seven clouds: Ophiuchus, Taurus, Corona Australis, Lupus, Chamaeleon, Perseus and Orion A, and computed a long-term brightness trend for each of ~560,000 stars. Plus a control field near the south Galactic pole, where there is no dust.",
          "<b>Why this is not an instrument artefact.</b> Some stars fade and others brighten, while a calibration drift would push all of them one way. Neighbouring stars have unrelated trends. The effect is the same for bright and faint stars, giants and dwarfs. Stars behind a cloud were compared with dust-free partners of the same brightness and the same observed colour: trends behind the cloud are 1.2–3 times stronger. In the dust-free control none of this appears: no growth with the sightline shift, no difference between pairs.",
          "<b>Scale and law.</b> The dust column changes by ~0.3% over a 15–20 AU shift. The spread grows as Δx<sup>β</sup>. Trend slopes over 5.5 yr give <b>β = 0.38 ± 0.02</b>, the per-star brightness differences (below) give <b>0.44 ± 0.01</b>. Overall, corrected with an injection test on synthetic dust, <b>β = 0.42 ± 0.05</b>: close to the HI law on AU scales (0.375), firmly below Kolmogorov (5/6). If the cloud's motion is replaced by a wrong one, the growth disappears: the signal is tied to the star's motion relative to the cloud. A check with an independent 3D dust map (Edenhofer et al. 2024) confirms the growth (β = 0.42 ± 0.02 with the slope method), and almost all dust on these sightlines (~88%) lies in the cloud itself. Extrapolated upward it gives ~4–5% fluctuations at 0.1 pc, a normal value: this looks like one shallow spectrum from 0.1 pc down to ~10 AU. The dust that changes the brightness moves with the cloud: assuming it is at rest relative to the Sun makes the fit much worse. Stars moving along and across the magnetic field (direction from Planck polarization) show no difference — less than 20%. The translucent, non-star-forming Ursa Major clouds show the same signal: in all eight clouds the fluctuations are 0.3–0.6% of the extinction at 15 AU.",
          "<b>The colour points to dust.</b> Dust dims blue light more than red, so behind a cloud the brightness in Gaia's blue band (BP) should change about 1.34 times as much as in G, and in the red band (RP) 0.75 times as much. Colour cannot be measured for a single star, but for a stack of ~23,000 pairs it was: <b>1.28 ± 0.08 and 0.69 ± 0.04</b>. This matches dust. A grey glitch, equal in all bands, is ruled out. Dust-free stars have trends of a different colour.",
          "<b>Caveats.</b> The colour is measured for the stack, not for single stars. It rules out a colourless glitch and cool starspots. Hot faculae (bright regions on a star) are close to dust in colour, so they were tested separately: against partners of the same true temperature and the same short-term brightness jitter the excess does not shrink, and it is complete in the quietest stars. So it is not stellar activity. The main arguments against stellar variability are the growth with the sightline shift and the pair test. Extinction E(BP−RP) comes from Gaia itself, without an independent dust map. DR4 BP/RP epoch photometry received an ad-hoc calibration correction; it is the same for stars of equal brightness and colour and cancels in the pair test. The dust-free trend level differs between fields (0.2–0.5 mmag/yr), so only the growth within each field is compared.",
        ],
      },
      numbers: [
        { v: "7", l: { ru: "облаков, во всех один и тот же эффект", en: "clouds, all showing the same effect" } },
        { v: "2–30 а.е.", vEn: "2–30 AU", l: { ru: "смещение луча зрения в облаке за 5,5 года", en: "sightline shift through the cloud in 5.5 yr" } },
        { v: "×1,2–3", vEn: "×1.2–3", l: { ru: "сильнее тренды за облаком, чем у пар без пыли", en: "stronger trends behind clouds than in dust-free pairs" } },
        { v: "0,86 ± 0,09", vEn: "0.86 ± 0.09", l: { ru: "то же отношение в контроле без пыли", en: "the same ratio in the dust-free control" } },
        { v: "1,28 : 1 : 0,69", vEn: "1.28 : 1 : 0.69", l: { ru: "цвет трендов BP : G : RP; у пыли 1,34 : 1 : 0,75", en: "trend colour BP : G : RP; dust gives 1.34 : 1 : 0.75" } },
      ],
      viz: [
        { anim: "dust", title: { ru: "Как это работает", en: "How it works" }, sub: { ru: "Облако проплывает перед звездой; кривая внизу — блеск звезды. Сгустки пыли размером в десятки а.е. медленно меняют его.", en: "The cloud drifts in front of the star; the curve below is the star's brightness. Dust clumps tens of AU across slowly change it." } },
        { chart: "dust_env", title: { ru: "Тренды растут с плотностью облака", en: "Trends grow with cloud density" }, sub: { ru: "Каждая точка — тысячи звёзд. По горизонтали: покраснение облака вокруг звезды (медиана соседей в радиусе 6′). Серый кружок — поле без пыли.", en: "Each point is thousands of stars. Horizontal: reddening of the cloud around the star (median of neighbours within 6′). Grey ring: the dust-free field." } },
        { chart: "dust_dx", title: { ru: "…и со смещением луча в облаке", en: "…and with the sightline shift through the cloud" }, sub: { ru: "Вклад пыли в разброс трендов (за облаком минус пара без пыли той же температуры и силы тяжести), поделённый на амплитуду своего облака и бина покраснения: тогда все облака ложатся на одну кривую. Сплошная линия — подгонка, светлый пунктир — колмогоровская турбулентность, тёмный пунктир — газ HI по пульсарам. Полые серые кружки — поле без пыли.", en: "Dust contribution to the trend spread (behind the cloud minus a dust-free partner of the same temperature and gravity), divided by the amplitude of each cloud and extinction bin, so all clouds fall on one curve. Solid: fit; light dashed: Kolmogorov turbulence; dark dashed: HI gas from pulsars. Hollow grey rings: the dust-free field." }, caveat: { ru: "Партнёр подобран по истинной температуре и силе тяжести, у каждого бина покраснения своя амплитуда. Прежние пары по видимому цвету давали завышенный наклон (0,8): холодные партнёры сами переменнее.", en: "Partners are matched in true temperature and surface gravity; each extinction bin has its own amplitude. The earlier pairs matched in observed colour gave a too steep slope (0.8): cool partners are more variable themselves." } },
        { chart: "dust_sf", title: { ru: "Проверка внутри каждой звезды", en: "A check inside each star" }, sub: { ru: "Как расходится блеск звезды между двумя наблюдениями, разделёнными интервалом от 4 месяцев до 5 лет. За интервал луч сдвигается в облаке на Δx: из-за движения звезды относительно облака и из-за движения Gaia вокруг Солнца. Звёзды разбиты на трети по скорости относительно облака. Если это пыль, все они ложатся на одну кривую по Δx — так и есть. По времени они расходятся: быстрые звёзды при том же интервале набирают больше пыли.", en: "How a star's brightness differs between two observations separated by 4 months to 5 years. Over that interval the sightline moves through the cloud by Δx, because the star moves relative to the cloud and Gaia moves around the Sun. Stars are split into thirds by speed relative to the cloud. If this is dust, they all fall on one curve in Δx, and they do. In time they separate: at the same interval fast stars cross more dust." }, caveat: { ru: "Каждое облако поделено на свою амплитуду. Если дать свободный сдвиг каждому интервалу (убрать всё, что не зависит от скорости), β = 0,48 ± 0,06. Учёт движения Gaia сильнее всего улучшает интервалы около полугода, где он почти вдвое увеличивает сдвиг луча. Общая для всех звёзд поля калибровочная добавка вычтена. Цвет этого избытка во времени близок к пылевому: ΔBP/ΔG = 1,45, ΔRP/ΔG = 0,79 после вычитания общей для поля калибровочной добавки (у пыли 1,33 и 0,75; у звёздной активности ΔBP/ΔG ≤ 1,25). Около половины избытка на больших интервалах дают ~10% звёзд с очень сильными изменениями — это тоже в основном пыль (её цвет), то есть пыль распределена клочками. Поэтому разброс считается простым средним квадратом: медианная оценка искажает такие редкие скачки. Молодых звёзд в выборке нет: все кандидаты YSO в DR4 помечены как переменные и исключены с самого начала.", en: "Each cloud is divided by its own amplitude. With a free offset for every interval (removing everything that does not depend on speed), β = 0.48 ± 0.06. Including Gaia's orbit helps most at intervals near half a year, where it nearly doubles the sightline shift. A calibration term common to all stars of the field is removed. The colour of this excess over time is close to dust: ΔBP/ΔG = 1.45, ΔRP/ΔG = 0.79 after removing a field-wide calibration term (dust 1.33 and 0.75; stellar activity gives ΔBP/ΔG ≤ 1.25). About half of the excess at long intervals comes from ~10% of stars with very strong changes; their colour shows this is mostly dust too, so the dust is clumpy. So the spread is computed as a plain mean square: a median-based estimate distorts such rare jumps. There are no young stars in the sample: every DR4 YSO candidate is flagged variable and was excluded from the start." } },
        { chart: "dust_ratio", title: { ru: "Пары с тем же блеском и цветом", en: "Pairs with the same brightness and colour" }, sub: { ru: "Каждой звезде за облаком (E > 0,5) подобрана звезда того же поля без пыли с тем же G и тем же наблюдаемым цветом BP−RP. Значение 1 — разницы нет.", en: "Each star behind a cloud (E > 0.5) is paired with a dust-free star of the same field with the same G and the same observed BP−RP colour. A value of 1 means no difference." } },
        { chart: "dust_chroma", title: { ru: "Цвет избыточных трендов", en: "Colour of the excess trends" }, sub: { ru: "Во сколько раз за облаком меняется блеск в синей (по вертикали) и красной (по горизонтали) полосах Gaia относительно G. Каждая точка — тысячи пар «звезда за облаком — звезда без пыли» с тем же блеском и цветом. Пыль — белый крестик.", en: "How much the brightness behind a cloud changes in Gaia's blue (vertical) and red (horizontal) bands relative to G. Each point is thousands of pairs of a star behind the cloud and a dust-free star of the same brightness and colour. Dust is the white cross." }, caveat: { ru: "Модели звёзд построены по реальным цветам Gaia звёзд без пыли. При подборе пар по истинной температуре и дрожи пыль подходит заметно лучше факелов.", en: "Stellar models use real Gaia colours of dust-free stars. With pairs matched in true temperature and jitter, dust fits clearly better than faculae." } },
      ],
      figures: [
        { src: "img/taurus_top_lightcurves.png", cap: { ru: "Восемь звёзд за облаком Тельца с самыми сильными плавными трендами блеска", en: "Eight stars behind the Taurus cloud with the strongest smooth brightness trends" } },
      ],
      links: [
        { href: GH + "exoplanets/results/ism_trends/REPORT.md", l: { ru: "Полный отчёт", en: "Full report (Russian)" } },
        { href: GH + "exoplanets/scripts/ism_colour_trends.py", l: { ru: "Код", en: "Code" } },
        { href: GH + "exoplanets/scripts/ism_chroma.py", l: { ru: "Код: цвет трендов", en: "Code: trend colour" } },
        { href: GH + "exoplanets/scripts/ism_sf.py", l: { ru: "Код: структурная функция внутри звёзд", en: "Code: per-star structure function" } },
        { href: GH + "exoplanets/scripts/ism_edenhofer.py", l: { ru: "Код: 3D-карта пыли Edenhofer", en: "Code: Edenhofer 3D dust map" } },
      ],
      sources: { ru: "Сравнение: Deshpande et al. 2000 (структура HI на масштабах а.е.); Haggard et al. 2024, <a href='https://arxiv.org/abs/2408.03467'>arXiv:2408.03467</a> (переменное поглощение в центре Галактики).", en: "Context: Deshpande et al. 2000 (AU-scale HI structure); Haggard et al. 2024, <a href='https://arxiv.org/abs/2408.03467'>arXiv:2408.03467</a> (variable extinction towards the Galactic Centre)." },
    },
    {
      id: "kepler603",
      kicker: { ru: "Kepler · время транзитов", en: "Kepler · transit timing" },
      title: { ru: "Kepler-603: невидимый гигант сбивает расписание планеты больше чем на сутки", en: "Kepler-603: an unseen giant pushes a planet more than a day off schedule" },
      status: [["partial", { ru: "сами отклонения известны с 2013 г.; планета-возмутитель, её масса и период нигде не опубликованы", en: "the timing variations are known since 2013; the perturbing planet, its mass and period are not published anywhere" }], ["candidate", { ru: "в Skydex с 11.12.2026", en: "in Skydex since 2026-12-11" }]],
      lead: {
        ru: "Планета Kepler-603 b (период 21 сутки) приходит к своему транзиту то раньше, то позже расписания: размах почти 40 часов. Две другие известные планеты этого объяснить не могут. Подбор по N-тел указывает на невидимую планету массой ~1,25 Юпитера с периодом 62,85 суток.",
        en: "Planet Kepler-603 b (21-day period) reaches transit early or late, with a spread of almost 40 hours. The two other known planets cannot explain this. An N-body fit points to an unseen planet of ~1.25 Jupiter masses with a 62.85-day period.",
      },
      body: {
        ru: [
          "Планеты в одной системе тянут друг друга, и из-за этого транзиты слегка «гуляют» по времени. Обычно это минуты. У Kepler-603 b — больше полусуток, и у внешней планеты c такой же по форме изгиб в 1,5 часа. Но периоды b и c не находятся в резонансе, поэтому друг друга так раскачать они не могут.",
          "Мы перемерили все транзиты, добавили времена из каталога Holczer et al. 2016 и перебрали 1840 моделей с дополнительной планетой на периодах 8–110 суток. Лучшая — планета на 62,85 сут (62,77–62,92), около резонансов 3:1 с b и 2:1 с c. Она должна раскачивать звезду со скоростью ~55 м/с — это можно проверить спектрографом. Следующие транзиты c: март, июль и ноябрь 2027.",
        ],
        en: [
          "Planets in one system tug on each other, so their transits wander in time — usually by minutes. For Kepler-603 b it is more than half a day, and the outer planet c shows a 1.5-hour arc of the same shape. But b and c are not in resonance and cannot drive each other this hard.",
          "We re-measured all transits, added the times from Holczer et al. 2016 and ran 1840 fits with an extra planet at 8–110 days. The best is a planet at 62.85 d (62.77–62.92), near the 3:1 resonance with b and 2:1 with c. It should make the star wobble at ~55 m/s, testable with a spectrograph. Next transits of c: March, July and November 2027.",
        ],
      },
      numbers: [
        { v: "~40 ч", vEn: "~40 h", l: { ru: "размах отклонений транзитов b", en: "peak-to-peak transit offsets of b" } },
        { v: "62,85 сут", vEn: "62.85 d", l: { ru: "период невидимой планеты", en: "period of the unseen planet" } },
        { v: "~1,25 M♃", vEn: "~1.25 M♃", l: { ru: "её минимальная масса", en: "its minimum mass" } },
        { v: "~55 м/с", vEn: "~55 m/s", l: { ru: "ожидаемое колебание скорости звезды", en: "expected stellar velocity wobble" } },
      ],
      viz: [
        { anim: "ttv", title: { ru: "Что такое сдвиг транзитов", en: "What a transit-timing shift is" }, sub: { ru: "Планета проходит по диску звезды, блеск ненадолго падает. Если её тянет соседка, провал приходит раньше или позже пунктира «по расписанию». Внизу копится график сдвигов.", en: "A planet crosses the star and the light dips. If a neighbour tugs on it, the dip comes before or after the dashed 'on schedule' line. Below, the offsets pile up." } },
        { chart: "k603_oc", title: { ru: "Измеренные времена транзитов Kepler-603 b", en: "Measured transit times of Kepler-603 b" }, sub: { ru: "Отклонение от строгого расписания (линейных эфемерид), часы. Наши измерения и независимые времена Holczer et al. 2016 совпадают.", en: "Offset from a strict schedule (linear ephemeris), hours. Our measurements agree with the independent times of Holczer et al. 2016." } },
      ],
      figures: [
        { src: "img/k603_fig1_oc.png", cap: { ru: "Времена транзитов b и c и лучшая N-тел модель с невидимой планетой", en: "Transit times of b and c with the best N-body model including the unseen planet" } },
        { src: "img/k603_fig4_forecast.png", cap: { ru: "Прогноз будущих транзитов c", en: "Forecast of upcoming transits of c" } },
      ],
      links: [
        { href: GH + "exoplanets/results/kepler603/REPORT.md", l: { ru: "Отчёт", en: "Report (Russian)" } },
        { href: "https://skydex.org/kepler-603-hidden-giant", l: { ru: "Запись в Skydex", en: "Skydex entry" } },
      ],
      sources: { ru: "Ранее: Mazeh et al. 2013, <a href='https://arxiv.org/abs/1301.5499'>arXiv:1301.5499</a>; Holczer et al. 2016, <a href='https://arxiv.org/abs/1606.01744'>arXiv:1606.01744</a>; Jontof-Hutter et al. 2022 исключили систему как «невзаимодействующую».", en: "Earlier: Mazeh et al. 2013, <a href='https://arxiv.org/abs/1301.5499'>arXiv:1301.5499</a>; Holczer et al. 2016, <a href='https://arxiv.org/abs/1606.01744'>arXiv:1606.01744</a>; Jontof-Hutter et al. 2022 set the system aside as 'non-interacting'." },
    },
    {
      id: "triples",
      kicker: { ru: "Kepler + TESS · затменные двойные", en: "Kepler + TESS · eclipsing binaries" },
      title: { ru: "Две пары звёзд с невидимой третьей", en: "Two star pairs with an unseen third star" },
      status: [["partial", { ru: "KOI-190: тройственность предполагалась, обратная орбита третьей звезды — новое", en: "KOI-190: a triple was suspected; the retrograde orbit of the third star is new" }], ["new", { ru: "KOI-6017: публикаций нет", en: "KOI-6017: no publications" }]],
      lead: {
        ru: "Обе — пары звёзд, которые затмевают друг друга. Если рядом есть третья звезда, пара движется вокруг неё, и затмения приходят то раньше, то позже: свету приходится идти разное расстояние, а третья звезда ещё и тянет пару.",
        en: "Both are pairs of stars that eclipse each other. If a third star is nearby, the pair orbits it and eclipses arrive early or late: light travels different distances, and the third star also tugs on the pair.",
      },
      body: {
        ru: [
          "<b>KOI-190</b> (затмения каждые 12,3 сут). Сдвиг затмений повторяется с периодом ~270 суток. Модель N-тел с учётом светового времени даёт третью звезду массой ~0,10 M☉ на <b>обратной (ретроградной) орбите</b>: она обращается навстречу вращению пары, с наклоном ~150°. Новые затмения TESS 2024 года ложатся на прогноз этой модели.",
          "<b>KOI-6017</b> (затмения каждые 5,26 сут). И главные, и вторичные затмения Kepler смещаются по одной и той же дуге — значит, это не поворот орбиты, а третье тело. TESS видит, что дуга развернулась, а Gaia DR4 независимо видит ускорение звезды (значимость 18,8). Период третьего тела — больше ~6,5 лет.",
        ],
        en: [
          "<b>KOI-190</b> (eclipses every 12.3 d). The eclipse shift repeats every ~270 days. An N-body model with light-travel time gives a third star of ~0.10 M☉ on a <b>retrograde orbit</b>, moving against the pair's orbit at ~150° inclination. New TESS eclipses from 2024 follow the model's prediction.",
          "<b>KOI-6017</b> (eclipses every 5.26 d). Both primary and secondary Kepler eclipses drift along the same arc, so this is not orbital precession but a third body. TESS sees the arc turning over, and Gaia DR4 independently sees the star accelerating (significance 18.8). The third body's period is longer than ~6.5 years.",
        ],
      },
      numbers: [
        { v: "~270 сут", vEn: "~270 d", l: { ru: "орбита третьей звезды KOI-190", en: "third-star orbit of KOI-190" } },
        { v: "~150°", vEn: "~150°", l: { ru: "наклон: обратная орбита", en: "inclination: retrograde" } },
        { v: "> 6,5 лет", vEn: "> 6.5 yr", l: { ru: "период третьего тела KOI-6017", en: "third-body period of KOI-6017" } },
        { v: "18,8σ", vEn: "18.8σ", l: { ru: "ускорение KOI-6017 в Gaia DR4", en: "Gaia DR4 acceleration of KOI-6017" } },
      ],
      viz: [
        { chart: "k190_oc", title: { ru: "KOI-190: сдвиг затмений и модель с обратной орбитой", en: "KOI-190: eclipse timing and the retrograde model" }, sub: { ru: "Серая линия — модель; между миссиями она — предсказание, проверенное TESS.", en: "Grey line: the model; between the missions it is a prediction, tested by TESS." } },
        { chart: "k6017_oc", title: { ru: "KOI-6017: главные и вторичные затмения на одной дуге", en: "KOI-6017: primary and secondary eclipses on one arc" }, sub: { ru: "Kepler-точки усреднены по 10 (главные) и 6 (вторичные) затмений. Парабола Kepler предсказала бы TESS на 80–200 мин раньше — дуга развернулась.", en: "Kepler points are averages of 10 (primary) and 6 (secondary) eclipses. The Kepler parabola would put TESS 80–200 min earlier: the arc has turned over." } },
      ],
      figures: [{ src: "img/koi190_fig1.png", cap: { ru: "KOI-190: подгонка N-тел", en: "KOI-190: N-body fit" } }],
      links: [
        { href: "https://skydex.org/koi-190-retrograde-third-star", l: { ru: "KOI-190 в Skydex", en: "KOI-190 on Skydex" } },
        { href: "https://skydex.org/koi-6017-third-body", l: { ru: "KOI-6017 в Skydex", en: "KOI-6017 on Skydex" } },
        { href: GH + "exoplanets/results/fp_ss_shallow/REPORT.md", l: { ru: "Отчёт по выборке", en: "Sample report (Russian)" } },
      ],
      sources: { ru: "Ранее о KOI-190: Santerne et al. 2012 (вероятно тройная); Mazeh et al. 2013 (период сдвига ~267 сут, без модели).", en: "Earlier on KOI-190: Santerne et al. 2012 (likely triple); Mazeh et al. 2013 (~267-d timing period, no model)." },
    },
    {
      id: "kepler74",
      kicker: { ru: "Kepler + TESS · горячий юпитер", en: "Kepler + TESS · hot Jupiter" },
      title: { ru: "Kepler-74 b приходит раньше на 20–50 минут", en: "Kepler-74 b arrives 20–50 minutes early" },
      status: [["disputed", { ru: "Wang et al. 2026 (arXiv:2611.07427) по тем же данным предпочли постоянный период", en: "Wang et al. 2026 (arXiv:2611.07427) preferred a constant period from the same data" }]],
      lead: {
        ru: "В TESS (2021–2024) транзиты этого горячего юпитера приходят на 21–50 минут раньше расписания, рассчитанного по Kepler. Изгиб был виден уже в самих данных Kepler, и парабола по Kepler предсказывает TESS.",
        en: "In TESS (2021–2024) the transits of this hot Jupiter arrive 21–50 minutes before the schedule computed from Kepler. The curvature is already present in the Kepler data, and a Kepler-only parabola predicts TESS.",
      },
      body: {
        ru: [
          "Лучшее объяснение — невидимый спутник звезды (красный карлик не легче ~0,18 M☉ на орбите в десятки лет): звезда с планетой движется вокруг общего центра масс, и свет транзитов приходит раньше. Падение планеты на звезду потребовало бы скорости в 20 раз выше рекордной.",
          "<b>Противоречие.</b> В ноябре 2026 Wang et al. опубликовали анализ тех же транзитов Kepler и TESS (вместе с модельными точками будущей миссии) и не нашли изменения периода. Это нужно разобрать. Решит один транзит: <b>2 июня 2027</b> он ожидается в 18:17–18:39 UTC, на 0,7–1,1 часа раньше постоянного периода. Хватит метрового телескопа.",
        ],
        en: [
          "The best explanation is an unseen stellar companion (a red dwarf of at least ~0.18 M☉ on a decades-long orbit): the star and planet orbit a common centre of mass, and the transit light arrives early. Orbital decay would need a rate 20 times above the record.",
          "<b>Tension.</b> In November 2026 Wang et al. analysed the same Kepler and TESS transits (together with simulated points of a future mission) and found no period change. This has to be sorted out. One transit will decide it: on <b>2 June 2027</b> it is expected at 18:17–18:39 UTC, 0.7–1.1 h before a constant period. A 1-m telescope is enough.",
        ],
      },
      numbers: [
        { v: "21–50 мин", vEn: "21–50 min", l: { ru: "раньше в TESS", en: "early in TESS" } },
        { v: "5σ", vEn: "5σ", l: { ru: "изгиб уже в данных Kepler", en: "curvature within Kepler alone" } },
        { v: "2 июня 2027", vEn: "2 June 2027", l: { ru: "транзит, который всё решит", en: "the transit that decides it" } },
      ],
      viz: [],
      figures: [{ src: "img/kepler74_oc_models.png", cap: { ru: "Kepler-74 b: отклонения времён транзитов и модели", en: "Kepler-74 b: transit-time offsets and models" } }],
      links: [
        { href: GH + "exoplanets/results/kepler74/REPORT.md", l: { ru: "Отчёт", en: "Report (Russian)" } },
        { href: "https://arxiv.org/abs/2611.07427", l: { ru: "Wang et al. 2026", en: "Wang et al. 2026" } },
      ],
    },
    {
      id: "gaia",
      kicker: { ru: "Gaia DR4 · ускорения и орбиты", en: "Gaia DR4 · accelerations and orbits" },
      title: { ru: "Gaia DR4 чувствует невидимых спутников у звёзд Kepler", en: "Gaia DR4 feels unseen companions of Kepler stars" },
      status: [["new", { ru: "необъяснённые ускорения шести звёзд с планетами, KOI-2677 и KOI-5850 нигде не опубликованы", en: "the unexplained accelerations of six planet hosts, KOI-2677 and KOI-5850 are unpublished" }], ["partial", { ru: "Kepler-1130: спутник уже найден по лучевым скоростям (Weiss et al. 2024), Gaia его подтверждает", en: "Kepler-1130: the companion was already found with radial velocities (Weiss et al. 2024); Gaia confirms it" }], ["partial", { ru: "KIC 3346436: затмение известно (Kawahara & Masuda 2019), совпадение с орбитой DR4 — новое", en: "KIC 3346436: the eclipse is known (Kawahara & Masuda 2019); the match with the DR4 orbit is new" }]],
      lead: {
        ru: "Gaia DR4 измеряет не только положения звёзд, но и их ускорения и орбиты. Мы сравнили это с тем, что известно о звёздах с планетами Kepler.",
        en: "Gaia DR4 measures not only stellar positions but also their accelerations and orbits. We compared this with what is known about Kepler planet hosts.",
      },
      body: {
        ru: [
          "<b>Kepler-1130</b> (четыре планеты, 254 пк). Gaia видит ускорение звезды со значимостью ~70σ, направленное почти <b>прочь</b> от компаньона в 3,5″ (разница ~165°) и в ~4000 раз сильнее, чем он мог бы дать. Мы приняли это за новое невидимое тело, но повторная проверка показала: близкий спутник уже найден по лучевым скоростям — звезда Kepler-1130 B, ~0,21 M☉ на вытянутой орбите в ~43 года (Weiss et al. 2024). Ускорение Gaia с ней согласуется: это независимое подтверждение, а не открытие. А вот у шести других звёзд с планетами (Kepler-1361, -1698, -1992, -725, -417, -517) ускорения пока ничем не объяснены и нигде не описаны.",
          "<b>KIC 3346436.</b> Kepler видел у этой звезды одно-единственное затмение в 2011 году. Gaia DR4 нашла орбиту спутника: 938,6 суток, эксцентриситет 0,56, наклон 92° — то есть почти с ребра. По этой орбите соединение приходится на 980 ± 29 сутки Kepler, а затмение было на 996-е. Совпадение.",
          "<b>KOI-2677.01 и KOI-5850.01.</b> У звёзд-хозяев этих кандидатов в DR4 есть орбиты. У KOI-2677 транзит Kepler попадает в 0,9 сут от соединения (случайно — ~1,5%): похоже на затмение красного карлика F-звездой. KOI-5850.01 — скользящее затмение красным карликом.",
        ],
        en: [
          "<b>Kepler-1130</b> (four planets, 254 pc). Gaia sees the star accelerating at ~70σ, almost <b>away</b> from the companion at 3.5″ (~165° apart) and ~4000 times stronger than it could cause. We took this for a new unseen body, but the re-check showed the close companion had already been found with radial velocities: Kepler-1130 B, ~0.21 M☉ on an eccentric ~43-yr orbit (Weiss et al. 2024). The Gaia acceleration agrees with it, an independent confirmation rather than a discovery. Six other planet hosts (Kepler-1361, -1698, -1992, -725, -417, -517), however, have accelerations that nothing explains and nobody has described.",
          "<b>KIC 3346436.</b> Kepler saw a single eclipse of this star in 2011. Gaia DR4 found the companion's orbit: 938.6 days, eccentricity 0.56, inclination 92°, nearly edge-on. This orbit puts a conjunction at Kepler day 980 ± 29; the eclipse happened on day 996. A match.",
          "<b>KOI-2677.01 and KOI-5850.01.</b> DR4 has orbits for the hosts of these candidates. For KOI-2677 the Kepler transit falls 0.9 d from conjunction (~1.5% by chance): it looks like an F star occulting a red dwarf. KOI-5850.01 is a grazing transit by a red dwarf.",
        ],
      },
      numbers: [
        { v: "~70σ", l: { ru: "ускорение Kepler-1130", en: "acceleration of Kepler-1130" } },
        { v: "6", l: { ru: "звёзд с планетами с необъяснёнными ускорениями", en: "planet hosts with unexplained accelerations" } },
        { v: "938,6 сут", vEn: "938.6 d", l: { ru: "орбита спутника KIC 3346436", en: "companion orbit of KIC 3346436" } },
        { v: "76", l: { ru: "звёзд Kepler с ускорениями в DR4 проверено", en: "Kepler hosts with DR4 accelerations checked" } },
      ],
      viz: [
        { chart: "k1130", title: { ru: "Kepler-1130: куда тянет звезду", en: "Kepler-1130: where the star is pulled" }, sub: { ru: "Вид на небо (север вверх, восток влево). Синий — компаньон в 3,5″, оранжевая стрелка — направление ускорения по Gaia DR4. Тянет не он, а близкий спутник Kepler-1130 B, найденный по лучевым скоростям.", en: "Sky view (north up, east left). Blue: the companion at 3.5″; orange arrow: acceleration direction from Gaia DR4. The pull comes not from it but from the close companion Kepler-1130 B found with radial velocities." } },
      ],
      figures: [
        { src: "img/koi2677.png", cap: { ru: "KOI-2677.01: транзит Kepler и соединение по орбите DR4", en: "KOI-2677.01: Kepler transit and the DR4 conjunction" } },
        { src: "img/koi5850.png", cap: { ru: "KOI-5850.01", en: "KOI-5850.01" } },
      ],
      links: [
        { href: GH + "exoplanets/results/gaia_dr4/accel_hosts/REPORT.md", l: { ru: "Ускорения хозяев Kepler", en: "Kepler host accelerations (Russian)" } },
        { href: "https://arxiv.org/abs/2304.00071", l: { ru: "Weiss et al. 2024 (Kepler-1130 B)", en: "Weiss et al. 2024 (Kepler-1130 B)" } },
        { href: GH + "exoplanets/results/kic3346436/REPORT.md", l: { ru: "KIC 3346436", en: "KIC 3346436" } },
        { href: GH + "exoplanets/results/gaia_dr4/candidates_check/REPORT.md", l: { ru: "KOI-2677 и KOI-5850", en: "KOI-2677 and KOI-5850" } },
      ],
    },
    {
      id: "mirror",
      kicker: { ru: "Gaia DR4 · eROSITA · тёмная материя", en: "Gaia DR4 · eROSITA · dark matter" },
      title: { ru: "Зеркальных звёзд в Gaia DR4 нет — и это даёт предел", en: "No mirror stars in Gaia DR4, and that sets a limit" },
      status: [["new", { ru: "поиска по DR4, eROSITA и XP-спектрам не публиковали; механизм аккреции Бонди не рассматривался", en: "no DR4, eROSITA or XP-spectra search published; Bondi accretion has not been considered" }], ["null", { ru: "кандидатов нет", en: "no candidates" }]],
      lead: {
        ru: "Если часть тёмной материи — «зеркальное» вещество, из него могут состоять звёзды. Через слабую связь с нашим веществом они захватывают обычный газ, и он слабо светится. В Gaia такие объекты выглядели бы как очень тусклые голубоватые звёзды ниже белых карликов.",
        en: "If part of dark matter is 'mirror' matter, it can form stars. Through a weak coupling to our matter they capture ordinary gas, which glows faintly. In Gaia they would look like very faint bluish stars below the white dwarfs.",
      },
      body: {
        ru: [
          "В Gaia DR4 нашлось 128 реальных объектов ниже последовательности белых карликов (43 новых по сравнению с DR3). Ни у одного нет эмиссии Hα в XP-спектрах, ни один не совпадает с рентгеновским источником eROSITA, а их движения — как у обычных старых холодных белых карликов. Признаков зеркальных звёзд нет.",
          "Отсюда предел: зеркальные звёзды старше миллиарда лет не могут составлять больше ~1–30% локальной тёмной материи при силе связи ε ≈ 3·10⁻¹⁰…10⁻⁹ — ниже космологических пределов.",
          "<b>Своя гипотеза.</b> В опубликованных работах зеркальная звезда набирает газ только прямыми попаданиями. Но для газа она — просто масса без ветра и магнитного поля, и должна собирать его как изолированная чёрная дыра (по Бонди), с радиусом захвата ~2 а.е. Тогда масса захваченного газа — до массы Земли за 10 млрд лет, и окно, которое оставляли прежние оценки, закрывается. Гипотеза не рецензирована.",
        ],
        en: [
          "Gaia DR4 contains 128 real objects below the white-dwarf sequence (43 new compared with DR3). None shows Hα emission in XP spectra, none matches an eROSITA X-ray source, and their motions are those of ordinary old cool white dwarfs. No sign of mirror stars.",
          "This gives a limit: mirror stars older than a billion years cannot make up more than ~1–30% of the local dark matter for a coupling ε ≈ 3·10⁻¹⁰…10⁻⁹, below the cosmological limits.",
          "<b>Our own hypothesis.</b> Published work lets a mirror star collect gas only by direct hits. But to ordinary gas it is just a mass without wind or magnetic field, and it should accrete like an isolated black hole (Bondi accretion), with a ~2 AU capture radius. Then the captured mass reaches an Earth mass in 10 Gyr, and the window left by earlier estimates closes. Not peer-reviewed.",
        ],
      },
      numbers: [
        { v: "128", l: { ru: "объектов ниже белых карликов", en: "objects below the white dwarfs" } },
        { v: "0", l: { ru: "с Hα или рентгеном", en: "with Hα or X-rays" } },
        { v: "~2 а.е.", vEn: "~2 AU", l: { ru: "радиус захвата газа по Бонди", en: "Bondi capture radius" } },
      ],
      viz: [],
      figures: [
        { src: "img/mm_summary_cmd.png", cap: { ru: "Диаграмма цвет–величина Gaia DR4 и где были бы зеркальные звёзды", en: "Gaia DR4 colour–magnitude diagram and where mirror stars would be" } },
        { src: "img/mm_epsilon_limits.png", cap: { ru: "Пределы на долю тёмной материи в зеркальных звёздах", en: "Limits on the dark-matter fraction in mirror stars" } },
        { src: "img/mm_bondi_limits.png", cap: { ru: "Пределы с аккрецией Бонди", en: "Limits with Bondi accretion" } },
      ],
      links: [
        { href: GH + "mirror-matter/README.md", l: { ru: "Проект", en: "Project" } },
        { href: GH + "mirror-matter/PREPRINT_DRAFT.md", l: { ru: "Черновик препринта", en: "Preprint draft" } },
      ],
      sources: { ru: "Howe et al. 2022, <a href='https://arxiv.org/abs/2112.05766'>arXiv:2112.05766</a>; Armstrong et al. 2023, <a href='https://arxiv.org/abs/2311.18086'>arXiv:2311.18086</a>; Cabral et al. 2026, <a href='https://arxiv.org/abs/2604.00106'>arXiv:2604.00106</a>.", en: "Howe et al. 2022, <a href='https://arxiv.org/abs/2112.05766'>arXiv:2112.05766</a>; Armstrong et al. 2023, <a href='https://arxiv.org/abs/2311.18086'>arXiv:2311.18086</a>; Cabral et al. 2026, <a href='https://arxiv.org/abs/2604.00106'>arXiv:2604.00106</a>." },
    },
    {
      id: "web",
      kicker: { ru: "SDSS DR17 · крупномасштабная структура", en: "SDSS DR17 · large-scale structure" },
      title: { ru: "Ячейки космической паутины: другой размер, беспорядочная форма", en: "Cells of the cosmic web: different sizes, disordered shapes" },
      status: [["new", { ru: "полный комбинаторный тип ячеек галактик не изучался (arXiv, поиск в сети, Skydex); объёмы и число граней известны (Way et al. 2011)", en: "the full combinatorial type of galaxy cells has not been studied (arXiv, web, Skydex); volumes and face counts are known (Way et al. 2011)" }]],
      lead: {
        ru: "Разобьём пространство на ячейки: каждой галактике достаётся область, которая ближе к ней, чем к другим (ячейки Вороного). У галактик ячейки очень разные по объёму. А по форме, при том же числе граней, они чуть реже симметричны, чем у случайных точек, и без следа порядка, который статистика легко замечает. Ровно такой дефицит даёт N-body симуляция ΛCDM с галактиками в гало, а случайное поле с тем же спектром мощности — нет.",
        en: "Split space into cells: each galaxy gets the region closer to it than to any other (Voronoi cells). Galaxy cells differ hugely in volume. In shape, at the same number of faces, they are slightly less often symmetric than random cells, with no trace of the order that the statistic readily detects. An N-body ΛCDM simulation with galaxies in haloes gives exactly this deficit; a random field with the same power spectrum does not.",
      },
      body: {
        ru: ["114 643 галактики SDSS (полная по светимости выборка, z = 0,02–0,10), точные трёхмерные ячейки, 38 209 из них внутри объёма. Для каждой — число граней, объём и полный «код Вайнберга» (точный тип многогранника). Сравнение — столько же случайных точек в том же объёме.",
          "<b>Проверки (декабрь 2026).</b> При том же числе граней доля симметричных ячеек у галактик на 1–2 процентных пункта ниже, чем у случайных точек. Так же ведут себя модельные скопления точек, а отталкивание (точки держатся на расстоянии, как пузыри в пене) даёт +4 п.п. и вдвое больше симметричных ячеек — значит, порядок статистика бы увидела. Дефицит не исчезает, когда «пальцы Бога» подавлены (каталог групп Tempel et al. 2017), не зависит от столкновений волокон SDSS и есть при всех порогах яркости. У самых ярких галактик искали «исключение гало» — избытка нет: их соседи в 6–20 Мпк, гораздо дальше размера гало. Дефицит сидит в ячейках, крупных для своего числа граней; ячейки галактик вдвое сильнее «перекошены» (галактика смещена от центра своей ячейки), но перекос дефицит не объясняет. Логнормальный ΛCDM-мок с тем же спектром мощности и тем же разбросом объёмов ячеек даёт дефицит втрое меньше (≈ −0,5 п.п.). А N-body мок, где галактики сидят в гало (UniverseMachine на симуляции Bolshoi-Planck), воспроизводит SDSS почти точно: −2,2 п.п. в реальном пространстве (SDSS без пальцев Бога: −2,0) и −1,3 в пространстве красных смещений (SDSS: −1,3…−1,5). Значит, дефицит — ожидаемый след того, как расставлены гало в ΛCDM, сверх спектра мощности. Спутники в группах ни при чём: без них дефицит в моке тот же."],
        en: ["114,643 SDSS galaxies (volume-limited, z = 0.02–0.10), exact 3D cells, 38,209 of them inside the core volume. For each: number of faces, volume and the full Weinberg code (the exact polyhedron type). Baseline: the same number of random points in the same volume.",
          "<b>Checks (December 2026).</b> At the same number of faces, galaxies have a 1–2 percentage points lower share of symmetric cells than random points. Toy clustered point sets behave the same way, while repulsion (points keeping their distance, like bubbles in a foam) gives +4 pp and twice as many symmetric cells, so order would be seen. The deficit survives when the fingers of God are suppressed (the Tempel et al. 2017 group catalogue), does not depend on SDSS fibre collisions and appears at every luminosity threshold. For the brightest galaxies we looked for halo exclusion and found no excess: their neighbours are 6–20 Mpc away, far beyond halo sizes. The deficit sits in cells that are large for their face count; galaxy cells are twice as lopsided (the galaxy sits off the centre of its cell), but lopsidedness does not explain the deficit. A lognormal ΛCDM mock with the same power spectrum and the same spread of cell volumes gives a third of the deficit (≈ −0.5 pp). An N-body mock with galaxies in haloes (UniverseMachine on the Bolshoi-Planck simulation) reproduces SDSS almost exactly: −2.2 pp in real space (SDSS without fingers of God: −2.0) and −1.3 in redshift space (SDSS: −1.3 to −1.5). So the deficit is the expected imprint of how haloes are arranged in ΛCDM, beyond the power spectrum. Satellites in groups do not matter: without them the mock deficit is the same."],
      },
      numbers: [
        { v: "1,39 / 0,45", vEn: "1.39 / 0.45", l: { ru: "разброс log объёма: галактики / случайные", en: "spread of log volume: galaxies / random" } },
        { v: "−1,2 ± 0,3 п.п.", vEn: "−1.2 ± 0.3 pp", l: { ru: "избыток симметричных ячеек при том же числе граней", en: "excess of symmetric cells at the same number of faces" } },
        { v: "+4,2 п.п.", vEn: "+4.2 pp", l: { ru: "то же у точек с отталкиванием (контроль)", en: "the same for repulsive points (control)" } },
      ],
      viz: [
        { anim: "cosmic3d", title: { ru: "Настоящие ячейки галактик SDSS в 3D", en: "Real cells of SDSS galaxies in 3D" }, sub: { ru: "Слой 72 × 72 × 12 Мпк около RA 185°, Dec 30°, z ≈ 0,066. Слева 259 галактик, справа случайные точки той же плотности. Ячейка — область, которая ближе к своей точке, чем к соседним; ячейки чуть сжаты, чтобы видеть внутрь, цвет — объём. Ползунок оставляет ячейки с одним числом граней: у галактик они бывают и крошечными, и огромными, у случайных точек почти одного размера. Скопления вытянуты к наблюдателю из-за собственных скоростей галактик («пальцы Бога»).", en: "A 72 × 72 × 12 Mpc slab near RA 185°, Dec 30°, z ≈ 0.066. Left: 259 galaxies; right: random points of the same density. A cell is the region closer to its point than to any neighbour; cells are shrunk slightly so you can see inside, colour shows volume. The slider keeps cells with one number of faces: galaxy cells range from tiny to huge, random cells are nearly the same size. Clusters are stretched towards the observer by the galaxies' own motions (\u201cfingers of God\u201d)." } },
        { chart: "web_sym", title: { ru: "Симметрия ячеек при том же числе граней", en: "Cell symmetry at the same number of faces" }, sub: { ru: "Насколько доля симметричных ячеек больше, чем у случайных точек (у моделей — чем у пуассоновских). Синие — галактики SDSS при разных порогах яркости, зелёные — проверки, фиолетовые — ΛCDM-моки (треугольники — логнормальное поле, квадраты — N-body UniverseMachine), серые и оранжевая — модельные процессы.", en: "How much larger the share of symmetric cells is than for random points (for the models, than for Poisson points). Blue: SDSS galaxies at different luminosity thresholds; green: checks; purple: ΛCDM mocks (triangles: lognormal field, squares: N-body UniverseMachine); grey and orange: toy point processes." } },
      ],
      figures: [],
      links: [{ href: GH + "cosmic-web/RESULTS.md", l: { ru: "Результаты", en: "Results" } }],
      sources: { ru: "Way et al. 2011, <a href='https://arxiv.org/abs/1009.0387'>arXiv:1009.0387</a>; Lazar et al., <a href='https://arxiv.org/abs/1401.1736'>arXiv:1401.1736</a> (топология случайных ячеек); Tempel et al. 2017, <a href='https://arxiv.org/abs/1704.04477'>arXiv:1704.04477</a> (группы SDSS, подавление «пальцев Бога»); Behroozi et al. 2019, <a href='https://arxiv.org/abs/1806.07893'>arXiv:1806.07893</a> (UniverseMachine, N-body мок).", en: "Way et al. 2011, <a href='https://arxiv.org/abs/1009.0387'>arXiv:1009.0387</a>; Lazar et al., <a href='https://arxiv.org/abs/1401.1736'>arXiv:1401.1736</a> (topology of random cells); Tempel et al. 2017, <a href='https://arxiv.org/abs/1704.04477'>arXiv:1704.04477</a> (SDSS groups, fingers-of-God suppression); Behroozi et al. 2019, <a href='https://arxiv.org/abs/1806.07893'>arXiv:1806.07893</a> (UniverseMachine, N-body mock)." },
    },
    {
      id: "null",
      kicker: { ru: "что искали и не нашли", en: "what we looked for and did not find" },
      title: { ru: "Отрицательные результаты тоже результаты", en: "Negative results are results too" },
      status: [["null", { ru: "с измеренной чувствительностью", en: "with measured sensitivity" }]],
      lead: {
        ru: "Исходная задача проекта — планеты, чьи транзиты сдвигаются на сутки. Таких в Kepler не нашлось. Но мы измерили, что могли бы найти, — и это тоже ограничение.",
        en: "The project started as a search for planets whose transits shift by days. None turned up in Kepler. But we measured what we could have found, and that is a constraint too.",
      },
      body: {
        ru: [
          "<b>Суточные сдвиги транзитов.</b> Четыре выборки объектов Kepler, поиск одиночных событий без периода в 3000 спокойных карликов и сглаженный QATS для слабых транзитов: суточных сдвигов нет. Внедрение 4000 искусственных планет показало, что амплитуда сдвига до 2 суток не мешает их найти.",
          "<b>Молодые коричневые карлики в K2.</b> 150 карликов возрастом 1–10 млн лет в Верхнем Скорпионе, Тельце и ρ Змееносца: транзитов нет. Значит, планет крупнее Юпитера на орбитах 1–20 суток у них меньше 15% (больше 6 R⊕ — меньше 18%, больше 4 R⊕ — меньше 26%). Таких пределов для молодых коричневых карликов мы не нашли в литературе.",
          "<b>Кандидаты в транзиты Gaia DR4.</b> Мы начали проверять их по TESS, но оказалось, что это уже сделала коллаборация Gaia (arXiv:2612.03385). Работу остановили как дубль.",
        ],
        en: [
          "<b>Day-scale transit shifts.</b> Four samples of Kepler objects, a period-free single-event search in 3000 quiet dwarfs and a smooth QATS for weak transits: no day-scale shifts. Injecting 4000 synthetic planets showed that shifts of up to 2 days do not hide them.",
          "<b>Young brown dwarfs in K2.</b> 150 brown dwarfs aged 1–10 Myr in Upper Sco, Taurus and ρ Oph: no transits. So planets larger than Jupiter on 1–20-day orbits occur around fewer than 15% of them (above 6 R⊕: below 18%; above 4 R⊕: below 26%). We found no such limits for young brown dwarfs in the literature.",
          "<b>Gaia DR4 transit candidates.</b> We started vetting them with TESS, then found the Gaia collaboration had already done it (arXiv:2612.03385). Stopped as a duplicate.",
        ],
      },
      numbers: [
        { v: "4000", l: { ru: "искусственных планет для проверки чувствительности", en: "synthetic planets injected to test sensitivity" } },
        { v: "< 15%", l: { ru: "юпитеров у молодых коричневых карликов (P = 1–20 сут)", en: "Jupiters around young brown dwarfs (P = 1–20 d)" } },
      ],
      viz: [],
      figures: [
        { src: "img/k2bd_limits.png", cap: { ru: "Верхние пределы на частоту планет у молодых коричневых карликов", en: "Upper limits on planet occurrence around young brown dwarfs" } },
      ],
      links: [
        { href: GH + "exoplanets/README.md", l: { ru: "Проект Kepler", en: "Kepler project" } },
        { href: GH + "exoplanets/results/k2_young_bd/note/note.pdf", l: { ru: "Заметка про коричневые карлики (PDF)", en: "Brown-dwarf note (PDF)" } },
      ],
    },
  ],
  footer: {
    ru: "Данные: ESA Gaia (DPAC), NASA Kepler, K2 и TESS (MAST), SDSS, eROSITA-DE, DESI. Работа: Vladimir Moor вместе с ИИ-ассистентом Claude. Статусы новизны — по проверке arXiv, поиска в сети и Skydex 14 декабря 2026; это не рецензированные результаты.",
    en: "Data: ESA Gaia (DPAC), NASA Kepler, K2 and TESS (MAST), SDSS, eROSITA-DE, DESI. Work: Vladimir Moor with the AI assistant Claude. Novelty status from arXiv, web and Skydex checks on 14 December 2026; these are not peer-reviewed results.",
  },
};
