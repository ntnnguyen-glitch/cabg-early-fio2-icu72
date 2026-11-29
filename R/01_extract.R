## Builds one private analytic file per database from the original MIMIC-IV
## v3.1 and eICU-CRD v2.0 csv.gz files: adults admitted to the ICU after
## coronary artery bypass grafting, with hourly summaries of the first 6 hours
## after ICU arrival.
## Time zero (T0): MIMIC-IV, first charted heart rate of the CVICU stay (the
## icustays intime can precede physical arrival from the operating room);
## eICU-CRD, unit admission (offset 0).
## Usage: Rscript R/01_extract.R <mimic_root> <eicu_root> <private_dir>

suppressPackageStartupMessages({ library(DBI); library(duckdb) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: Rscript R/01_extract.R <mimic_root> <eicu_root> <private_dir>")
roots <- list(mimic = normalizePath(args[1], mustWork = TRUE), eicu = normalizePath(args[2], mustWork = TRUE))
private <- args[3]; dir.create(private, recursive = TRUE, showWarnings = FALSE, mode = "0700"); private <- normalizePath(private)
here <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))))
if (startsWith(private, here)) stop("Use a private directory outside the repository.")
esc <- function(p) gsub("'", "''", p)
VASO_MIMIC <- "'221906','221289','221662','221653','221986','222315','221749'"
VENT_LABELS <- "'Tidal Volume (set)','Vent Rate','Pressure Support','Pressure Control','Plateau Pressure','Peak Insp. Pressure'"
VASO_EICU <- "norepinephrine|levophed|epinephrine|adrenalin|dopamine|dobutamine|milrinone|primacor|vasopressin|pitressin|phenylephrine|neo-synephrine"

extract <- function(src) {
  out <- file.path(private, paste0(src, ".parquet")); if (file.exists(out)) stop("Private extract exists: ", out)
  root <- roots[[src]]
  raw <- function(name) sprintf("read_csv('%s', header=true, all_varchar=true, delim=',', quote=chr(34),
      escape=chr(34), null_padding=true, strict_mode=false)", esc(file.path(root, paste0(name, ".csv.gz"))))
  con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE))
  dbExecute(con, "set threads = 6"); dbExecute(con, "set memory_limit = '12GB'")
  build <- function(name, sql) dbExecute(con, sprintf("create temp table %s as %s", name, sql))
  if (src == "mimic") {
    build("stays", sprintf("with i as (select *, row_number() over (partition by hadm_id order by intime::timestamp, stay_id) rn from %s),
        op as (select hadm_id, chartdate::date opdate from %s where regexp_matches(icd_code, '^361[0-9]|^021[0-3]')),
        v as (select distinct hadm_id, 1 valve from %s where regexp_matches(icd_code, '^(35[012]|02R[F-HJ]|02Q[F-HJ])'))
      select i.stay_id::bigint id, i.subject_id pid, i.hadm_id enc, 1 site, i.intime::timestamp intime, i.outtime::timestamp ex,
        h.dischtime::timestamp disch, coalesce(h.deathtime::timestamp, h.dischtime::timestamp) endobs, h.admittime::timestamp adm,
        h.hospital_expire_flag::int died, least(90, p.anchor_age::int + year(i.intime::timestamp) - p.anchor_year::int) age,
        (p.gender = 'M')::int male, coalesce(valve, 0) valve,
        (h.admission_type in ('ELECTIVE','SURGICAL SAME DAY ADMISSION'))::int planned,
        row_number() over (partition by i.subject_id order by i.intime::timestamp, i.stay_id) seq
      from i join %s p using(subject_id) join %s h using(subject_id, hadm_id) left join v using(hadm_id)
      where rn = 1 and i.first_careunit = 'Cardiac Vascular Intensive Care Unit (CVICU)'
        and exists (select 1 from op where op.hadm_id = i.hadm_id and op.opdate between i.intime::date - 1 and i.intime::date)
        and age >= 18 and p.gender in ('F','M') and i.outtime::timestamp > i.intime::timestamp and h.hospital_expire_flag in ('0','1')",
      raw("icu/icustays"), raw("hosp/procedures_icd"), raw("hosp/procedures_icd"), raw("hosp/patients"), raw("hosp/admissions")))
    build("ce", sprintf("select s.id, c.charttime::timestamp ct, itemid k, value txt, try_cast(valuenum as double) v
      from %s c join stays s on try_cast(c.stay_id as bigint) = s.id
      where itemid in ('220045','220179','220050','220181','220052','220210','220277','223835','220339','224700','226732','226512','226531','224639','226730','226707')
        and c.charttime::timestamp >= s.intime and c.charttime::timestamp < s.intime + interval 18 hour", raw("icu/chartevents")))
    build("anchor", "select id, min(ct) z from ce where k = '220045' and v between 20 and 250 group by id")
    build("patients", "select s.* exclude (intime, ex, disch, endobs, adm), a.z,
        date_diff('second', s.intime, a.z)/60.0 t0_delay,
        date_diff('second', a.z, s.ex)/60.0 dur, date_diff('second', a.z, s.disch)/60.0 hospital_end,
        date_diff('second', a.z, s.endobs)/60.0 obs, s.adm
      from stays s join anchor a using(id) where a.z < s.ex")
    ev <- "select p.id, floor(date_diff('second', p.z, ct)/3600.0) h, k, v, txt from ce join patients p using(id)
      where ct >= p.z and ct < p.z + interval 6 hour"
    labsql <- function(item, from_min, to_min, arterial = FALSE) sprintf("select p.id, date_diff('second', p.z, charttime::timestamp)/60.0 t, try_cast(valuenum as double) v, specimen_id sp
      from %s l join patients p on l.hadm_id = p.enc where itemid = '%s'
        and charttime::timestamp >= p.z + interval (%d) minute and charttime::timestamp < p.z + interval (%d) minute", raw("hosp/labevents"), item, from_min, to_min)
    build("creat_raw", labsql("50912", -1440, 120)); build("hgb_raw", labsql("51222", -1440, 120)); build("lact_raw", labsql("50813", 0, 180))
    build("pao2_raw", sprintf("with a as (select distinct specimen_id from %s where itemid = '52033' and upper(trim(value)) in ('ART','ART.','ARTERIAL')
        and hadm_id in (select enc from patients)) select r.* from (%s) r where r.sp in (select specimen_id from a)", raw("hosp/labevents"), labsql("50821", 180, 360)))
    build("vent", sprintf("select p.id, date_diff('second', p.z, starttime::timestamp)/60.0 s, date_diff('second', p.z, endtime::timestamp)/60.0 e
      from %s e join patients p on try_cast(e.stay_id as bigint) = p.id where itemid = '225792' and coalesce(statusdescription, '') <> 'Rewritten'", raw("icu/procedureevents")))
    build("vent3", "select distinct id, 1 vent3 from vent where s <= 180 and e > 180")
    build("vent6", "select distinct id, 1 vent6 from vent where s <= 360 and e > 360")
    build("vaso", sprintf("select distinct p.id, 1 vaso from %s e join patients p on try_cast(e.stay_id as bigint) = p.id
      where itemid in (%s) and try_cast(amount as double) > 0 and starttime::timestamp < p.z + interval 3 hour and endtime::timestamp > p.z", raw("icu/inputevents"), VASO_MIMIC))
    build("ett", "select distinct id, 1 ett36 from (select ce.id, ce.txt from ce join patients p using(id) where k = '226732'
        and ct >= p.z + interval 3 hour and ct < p.z + interval 6 hour) where txt in ('Endotracheal tube','Tracheostomy tube')")
    build("omr", sprintf("select p.id, arg_max(try_cast(o.result_value as double), o.chartdate::date) filter (where o.result_name = 'BMI (kg/m2)') bmi_omr
      from patients p join %s o on o.subject_id = p.pid where o.chartdate::date <= p.adm::date and o.chartdate::date >= p.adm::date - 365
        and o.result_name = 'BMI (kg/m2)' group by p.id", raw("hosp/omr")))
    build("anth", "select ce.id, coalesce(median(v) filter (where k in ('226512','224639') and v between 30 and 250), median(v * 0.4536) filter (where k = '226531' and v between 66 and 550)) wt,
        coalesce(median(v) filter (where k = '226730' and v between 120 and 220), median(v * 2.54) filter (where k = '226707' and v between 47 and 87)) ht, o.bmi_omr
      from ce left join omr o using(id) group by ce.id, o.bmi_omr")
    build("dx", sprintf("select p.id, coalesce(bool_or(regexp_matches(icd_code, '^(491|492|496|J43|J44)')), false)::int copd,
        coalesce(bool_or(regexp_matches(icd_code, '^(250|E08|E09|E10|E11|E13)')), false)::int diabetes
      from patients p left join %s d on d.hadm_id = p.enc group by p.id", raw("hosp/diagnoses_icd")))
    keys <- list(hr = "220045", cuff = "220179", art = "220050", mapc = "220181", mapa = "220052", rr = "220210", sat = "220277", fio = "223835", peep = c("220339", "224700"))
  } else {
    build("patients", sprintf("with i as (select *, row_number() over (partition by patienthealthsystemstayid order by
          hospitaladmitoffset::int desc, unitvisitnumber::int, patientunitstayid::int) rn from %s)
      select patientunitstayid::bigint id, uniquepid pid, patienthealthsystemstayid enc, hospitalid::int site, 0.0 t0_delay,
        unitdischargeoffset::int dur, hospitaldischargeoffset::int hospital_end, hospitaldischargeoffset::int obs,
        (hospitaldischargestatus = 'Expired')::int died, case when trim(age) = '> 89' then 90 else try_cast(age as int) end age_num,
        (gender = 'Male')::int male, starts_with(apacheadmissiondx, 'CABG alone')::int alone,
        (unitadmitsource in ('Operating Room','Recovery Room','PACU'))::int periop,
        try_cast(admissionweight as double) wt, try_cast(admissionheight as double) ht,
        row_number() over (partition by uniquepid order by patienthealthsystemstayid::bigint, patientunitstayid::bigint) seq
      from i where rn = 1 and starts_with(apacheadmissiondx, 'CABG') and age_num >= 18 and gender in ('Male','Female')
        and hospitaldischargestatus in ('Alive','Expired') and unitdischargeoffset::int > 0", raw("patient")))
    base <- sprintf("select p.id, floor(observationoffset::int/60) h, try_cast(heartrate as double) hr, try_cast(systemicsystolic as double) art,
        try_cast(systemicmean as double) mapa, try_cast(respiration as double) rr, try_cast(sao2 as double) sat
      from %s v join patients p on v.patientunitstayid::bigint = p.id where observationoffset::int >= 0 and observationoffset::int < least(dur, 360)", raw("vitalPeriodic"))
    ev <- sprintf("select id, h, k, v, null txt from (unpivot (%s) on hr, art, mapa, rr, sat into name k value v)
      union all select p.id, floor(observationoffset::int/60), 'cuff', try_cast(noninvasivesystolic as double), null from %s v join patients p on v.patientunitstayid::bigint = p.id
        where observationoffset::int >= 0 and observationoffset::int < least(dur, 360)
      union all select p.id, floor(observationoffset::int/60), 'mapc', try_cast(noninvasivemean as double), null from %s v join patients p on v.patientunitstayid::bigint = p.id
        where observationoffset::int >= 0 and observationoffset::int < least(dur, 360)
      union all select p.id, floor(respchartoffset::int/60),
        case when respchartvaluelabel in ('FiO2','FIO2 (%%)','Set Fraction of Inspired Oxygen (FIO2)') then 'fio' else 'peep' end,
        try_cast(replace(trim(respchartvalue), '%%', '') as double), null
        from %s v join patients p on v.patientunitstayid::bigint = p.id where respchartoffset::int >= 0 and respchartoffset::int < least(dur, 360)
          and respchartvaluelabel in ('FiO2','FIO2 (%%)','Set Fraction of Inspired Oxygen (FIO2)','PEEP','PEEP/CPAP','PEEP (cmH2O)')",
      base, raw("vitalAperiodic"), raw("vitalAperiodic"), raw("respiratoryCharting"))
    labsql <- function(name, from_min, to_min) sprintf("select p.id, labresultoffset::int t, try_cast(labresult as double) v, null sp from %s l
      join patients p on l.patientunitstayid::bigint = p.id where labname = '%s' and labresultoffset::int >= %d and labresultoffset::int < %d", raw("lab"), name, from_min, to_min)
    build("creat_raw", labsql("creatinine", -1440, 120)); build("hgb_raw", labsql("Hgb", -1440, 120)); build("lact_raw", labsql("lactate", 0, 180))
    build("pao2_raw", labsql("paO2", 180, 360))
    build("ventc", sprintf("select p.id, respchartoffset::int o from %s v join patients p on v.patientunitstayid::bigint = p.id
      where respchartvaluelabel in (%s) and respchartoffset::int between -60 and 360", raw("respiratoryCharting"), VENT_LABELS))
    build("vent3", "select distinct id, 1 vent3 from ventc where o >= 60 and o < 180")
    build("vent6", "select distinct id, 1 vent6 from ventc where o >= 240 and o < 360")
    build("ett", "select distinct id, 1 ett36 from ventc where o >= 180 and o < 360")
    build("vaso", sprintf("select distinct p.id, 1 vaso from %s d join patients p on d.patientunitstayid::bigint = p.id
      where regexp_matches(lower(drugname), '%s') and try_cast(infusionoffset as int) >= -60 and try_cast(infusionoffset as int) < 180
        and try_cast(drugrate as double) > 0", raw("infusionDrug"), VASO_EICU))
    build("anth", "select id, null::double wt2 from patients")
    build("dx", sprintf("select p.id, coalesce(bool_or(lower(pasthistorypath) like '%%copd%%' or lower(pasthistorypath) like '%%emphysema%%'), false)::int copd,
        coalesce(bool_or(lower(pasthistorypath) like '%%diabetes%%'), false)::int diabetes
      from patients p left join %s h on h.patientunitstayid::bigint = p.id group by p.id", raw("pastHistory")))
    keys <- list(hr = "hr", cuff = "cuff", art = "art", mapc = "mapc", mapa = "mapa", rr = "rr", sat = "sat", fio = "fio", peep = "peep")
  }
  rng <- list(hr = c(20, 250), cuff = c(40, 300), art = c(40, 300), mapc = c(25, 200), mapa = c(25, 200), rr = c(4, 80), sat = c(50, 100), fio = c(21, 100), peep = c(0, 40))
  meas <- vapply(names(rng), function(nm) {
    val <- if (nm == "fio") "case when v between .21 and 1 then v*100 when v between 21 and 100 then v end" else sprintf("case when v between %s and %s then v end", rng[[nm]][1], rng[[nm]][2])
    sprintf("median(%s) filter (where k in (%s)) %s", val, paste0("'", keys[[nm]], "'", collapse = ","), nm) }, "")
  build("hour", sprintf("select id, h, %s from (%s) group by id, h", paste(meas, collapse = ", "), ev))
  lastlab <- function(tab, lo, hi, nm, fun = "arg_max(val, t)") sprintf("select id, %s %s from (select id, t, avg(v) val from %s
      where v between %s and %s group by id, t having count(distinct v) = 1) group by id", fun, nm, tab, lo, hi)
  build("creat", lastlab("creat_raw", 0.1, 25, "cr")); build("hgb", lastlab("hgb_raw", 3, 25, "hgb"))
  build("lactate", lastlab("lact_raw", 0.1, 30, "lact", "max(val)")); build("pao2", lastlab("pao2_raw", 30, 700, "pao2", "median(val)"))
  build("summary", "select id, median(fio) filter (where h < 2) fa, median(fio) filter (where h >= 3) fb,
      median(sat) filter (where h >= 3) sb, median(hr) hr, median(coalesce(cuff, art)) sbp, median(rr) rr,
      median(hr) filter (where h < 3) hr03, median(coalesce(art, cuff)) filter (where h < 3) sbp03,
      median(coalesce(mapa, mapc)) filter (where h < 3) map03, median(rr) filter (where h < 3) rr03,
      median(peep) filter (where h < 2) peep, median(peep) filter (where h >= 3) peep36,
      median(fio) filter (where h < 2 and sat is not null) paired_a, median(fio) filter (where h >= 3 and sat is not null) paired_b,
      median(sat) filter (where h >= 3 and fio is not null) paired_sat,
      bool_or(art is not null)::int art_avail from hour group by id")
  cols <- if (src == "mimic") "p.* exclude (z, adm), an.wt, an.ht, an.bmi_omr" else "p.* exclude (age_num), age_num age"
  dbExecute(con, sprintf("copy (select %s, s.* exclude (id), c.cr, g.hgb, l.lact, o.pao2, coalesce(w3.vent3, 0) vent3, coalesce(w.vent6, 0) vent6,
      coalesce(e.ett36, 0) ett36, coalesce(a.vaso, 0) vaso, d.copd, d.diabetes
      from patients p left join summary s using(id) left join creat c using(id) left join hgb g using(id) left join lactate l using(id)
      left join pao2 o using(id) left join vent3 w3 using(id) left join vent6 w using(id) left join ett e using(id) left join vaso a using(id)
      left join dx d using(id) %s order by p.id) to '%s' (format parquet)", cols, if (src == "mimic") "left join anth an using(id)" else "", esc(out)))
  Sys.chmod(out, "0600")
  cat(src, dbGetQuery(con, sprintf("select count(*) n from '%s'", esc(out)))$n, "CABG ICU stays\n")
}
for (s in c("mimic", "eicu")) extract(s)
