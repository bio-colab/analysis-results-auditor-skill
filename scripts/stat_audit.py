#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
stat_audit.py — الطبقة الحتمية (A) لمِحَكّ التحليل والنتائج.

يفحص الاتساق الداخلي للأرقام المُبلَّغ عنها في بحث علمي — دون بيانات خام،
ودون إنترنت، ودون أي تبعيّات خارجية (Python القياسي فقط). كل ما يفعله هو
إعادة اشتقاق قيم مذكورة من قيم أخرى مذكورة، وكشف تعارضها.

ما يفعله بيقين شبه تام:
  1) statcheck  — يعيد اشتقاق p من إحصاءة الاختبار ودرجات حريتها (t/F/r/χ²/z)
                  ويكشف التعارض، ويميّز «تعارض القرار» (يقلب الدلالة عند α).
  2) GRIM       — يكشف أنّ متوسطاً مذكوراً مستحيل حسابياً مع حجم العيّنة المذكور
                  (لمقاييس مركّبة من أعداد صحيحة: ليكرت، عدّات).
  3) GRIMMER    — يمدّ GRIM إلى الانحرافات المعيارية/التباين.
  4) 2×2        — يعيد اشتقاق OR/RR/χ² وفترة الثقة من خلايا جدول تقاطعي.
  5) t-from-M   — يعيد اشتقاق t من متوسطَي مجموعتين وانحرافيهما وحجميهما.
  6) p-curve    — يوزّع قيم p الدالّة على مدرّج لتشخيص شكلها (قرينة لا حكم).
  7) المقارنات  — يعدّ الاختبارات الإحصائية ويرفع راية إن كثرت بلا تصحيح.

ما لا يفعله (يُعلَن صراحةً): لا يُعيد التحليل على بيانات خام (لا بيانات لديه)،
ولا يحكم على «طبيعية التوزيع» فعلاً، ولا يُثبت تلاعباً — بل يرفع قرائن على
سلّم ثقة. الرقم الذي لا يُبلَّغ عنه لا يمكن فحصه.

الاستعمال:
    python stat_audit.py paper.docx                 # ملخص للبشر
    python stat_audit.py paper.txt  --json out.json # تقرير مهيكل
    python stat_audit.py --self-test                # فحص ذاتي على أمثلة معروفة

ملاحظة منهجية: مخرجات هذا السكربت أدلّة يبني عليها المُحكِّم حكمه، لا أحكام
نهائية. اقرأ statistical-audit.md قبل تفسيرها.
"""
import sys, re, json, math, argparse, zipfile
from html import unescape

# ════════════════════════════════════════════════════════════════════════
# القسم 1: دوال التوزيع — مبنيّة يدوياً بلا تبعيّات (دقّة كافية للتدقيق)
# ════════════════════════════════════════════════════════════════════════

def _gammaln(x):
    """لوغاريتم دالة غاما (Lanczos)."""
    g = 7
    c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
         771.32342877765313, -176.61502916214059, 12.507343278686905,
         -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7]
    if x < 0.5:
        return math.log(math.pi / math.sin(math.pi * x)) - _gammaln(1 - x)
    x -= 1
    a = c[0]
    t = x + g + 0.5
    for i in range(1, g + 2):
        a += c[i] / (x + i)
    return 0.5 * math.log(2 * math.pi) + (x + 0.5) * math.log(t) - t + math.log(a)

def _betacf(a, b, x):
    """كسر متّصل لدالة بيتا الناقصة (Lentz)."""
    MAXIT, EPS, FPMIN = 300, 3.0e-12, 1.0e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < FPMIN: d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN: d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN: c = FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN: d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN: c = FPMIN
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < EPS:
            break
    return h

def _betai(a, b, x):
    """دالة بيتا الناقصة المنظَّمة I_x(a,b)."""
    if x <= 0.0: return 0.0
    if x >= 1.0: return 1.0
    lbeta = _gammaln(a + b) - _gammaln(a) - _gammaln(b)
    bt = math.exp(lbeta + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    else:
        return 1.0 - bt * _betacf(b, a, 1.0 - x) / b

def _gammainc(a, x):
    """دالة غاما الناقصة السفلى المنظَّمة P(a,x)."""
    if x <= 0.0: return 0.0
    if x < a + 1.0:  # متسلسلة
        ap, s, term = a, 1.0 / a, 1.0 / a
        for _ in range(500):
            ap += 1.0
            term *= x / ap
            s += term
            if abs(term) < abs(s) * 1.0e-12:
                break
        return s * math.exp(-x + a * math.log(x) - _gammaln(a))
    else:  # كسر متّصل → دالة غاما العليا ثم نطرح
        FPMIN = 1.0e-300
        b = x + 1.0 - a
        c = 1.0 / FPMIN
        d = 1.0 / b
        h = d
        for i in range(1, 500):
            an = -i * (i - a)
            b += 2.0
            d = an * d + b
            if abs(d) < FPMIN: d = FPMIN
            c = b + an / c
            if abs(c) < FPMIN: c = FPMIN
            d = 1.0 / d
            de = d * c
            h *= de
            if abs(de - 1.0) < 1.0e-12:
                break
        q = math.exp(-x + a * math.log(x) - _gammaln(a)) * h
        return 1.0 - q

def _norm_sf(z):
    """دالة البقاء للتوزيع الطبيعي المعياري (ذيل واحد علوي)."""
    return 0.5 * math.erfc(z / math.sqrt(2.0))

# احتمالات ذيلين (two-tailed p) لكل إحصاءة اختبار --------------------------

def p_from_t(t, df):
    t = abs(t)
    return _betai(df / 2.0, 0.5, df / (df + t * t))  # = 2*P(T>t) للذيلين

def p_from_f(f, df1, df2):
    if f <= 0: return 1.0
    return _betai(df2 / 2.0, df1 / 2.0, df2 / (df2 + df1 * f))  # علوي (F أحادي الذيل)

def p_from_chi2(chi2, df):
    if chi2 <= 0: return 1.0
    return 1.0 - _gammainc(df / 2.0, chi2 / 2.0)  # علوي

def p_from_r(r, df):
    r = abs(r)
    if r >= 1.0: return 0.0
    t = r * math.sqrt(df / (1.0 - r * r))
    return p_from_t(t, df)

def p_from_z(z):
    return 2.0 * _norm_sf(abs(z))  # ذيلين

# ════════════════════════════════════════════════════════════════════════
# القسم 2: statcheck — استخراج الإحصاءات وإعادة اشتقاق p
# ════════════════════════════════════════════════════════════════════════

# أنماط APA (وتتحمّل الفواصل العربية والمسافات). df قد يكون عدداً أو (df1, df2)/(df, N).
_NUM = r'[-+]?\d*\.?\d+'
_OP  = r'(<|>|=|≤|≥|<=|>=)'

STAT_PATTERNS = [
    # t(df) = val, p op val
    ('t',   re.compile(r'\bt\s*\(\s*(?P<df>%s)\s*\)\s*=\s*(?P<val>%s)\s*,\s*p\s*(?P<op>%s)\s*(?P<p>%s)' % (_NUM, _NUM, _OP, _NUM), re.I)),
    # F(df1, df2) = val, p op val
    ('F',   re.compile(r'\bF\s*\(\s*(?P<df1>%s)\s*,\s*(?P<df2>%s)\s*\)\s*=\s*(?P<val>%s)\s*,\s*p\s*(?P<op>%s)\s*(?P<p>%s)' % (_NUM, _NUM, _NUM, _OP, _NUM), re.I)),
    # r(df) = val, p op val
    ('r',   re.compile(r'\br\s*\(\s*(?P<df>%s)\s*\)\s*=\s*(?P<val>%s)\s*,\s*p\s*(?P<op>%s)\s*(?P<p>%s)' % (_NUM, _NUM, _OP, _NUM), re.I)),
    # χ²(df, N=..) = val, p op val  |  chi2(df)=val
    ('chi2', re.compile(r'(?:χ2|χ²|chi2|chi-square|كا2|كاي2|كاي تربيع)\s*\(\s*(?P<df>%s)\s*(?:,\s*N\s*=\s*%s\s*)?\)\s*=\s*(?P<val>%s)\s*,\s*p\s*(?P<op>%s)\s*(?P<p>%s)' % (_NUM, _NUM, _NUM, _OP, _NUM), re.I)),
    # z = val, p op val
    ('z',   re.compile(r'\bz\s*=\s*(?P<val>%s)\s*,\s*p\s*(?P<op>%s)\s*(?P<p>%s)' % (_NUM, _OP, _NUM), re.I)),
]

def _f(s):
    return float(s.replace(',', '.')) if isinstance(s, str) else float(s)

def _norm_op(op):
    return {'<=': '≤', '>=': '≥'}.get(op, op)

def _p_decimals(pstr):
    pstr = pstr.replace(',', '.')
    return len(pstr.split('.')[1]) if '.' in pstr else 0

def _reported_consistent(computed, op, reported):
    """هل قيمة p المحسوبة متّسقة مع (op reported) المُبلَّغة، ضمن تسامح التقريب؟"""
    d = _p_decimals(str(reported))
    tol = 0.5 * (10 ** (-d)) if d > 0 else 0.005  # نصف آخر منزلة
    tol = max(tol, 1e-4)
    if op == '=':
        return abs(computed - reported) <= tol + 1e-9
    if op in ('<', '≤', '<='):
        return computed <= reported + tol + 1e-9
    if op in ('>', '≥', '>='):
        return computed >= reported - tol - 1e-9
    return True

def run_statcheck(text, alpha=0.05):
    """يرجّع قائمة نتائج statcheck لكل إحصاءة موجودة."""
    results = []
    for kind, pat in STAT_PATTERNS:
        for m in pat.finditer(text):
            d = m.groupdict()
            try:
                val = _f(d['val']); op = _norm_op(d['op']); rep_p = _f(d['p'])
                if kind == 't':
                    comp = p_from_t(val, _f(d['df']))
                elif kind == 'F':
                    comp = p_from_f(val, _f(d['df1']), _f(d['df2']))
                elif kind == 'r':
                    comp = p_from_r(val, _f(d['df']))
                elif kind == 'chi2':
                    comp = p_from_chi2(val, _f(d['df']))
                elif kind == 'z':
                    comp = p_from_z(val)
                else:
                    continue
            except Exception:
                continue
            consistent = _reported_consistent(comp, op, rep_p)
            # تعارض القرار: هل يقع المحسوب والمُبلَّغ على طرفَي α؟
            reported_sig = (op in ('<', '≤', '<=') and rep_p <= alpha) or (op == '=' and rep_p < alpha)
            computed_sig = comp < alpha
            decision_error = (not consistent) and (reported_sig != computed_sig)
            results.append({
                'type': kind, 'excerpt': m.group(0).strip(),
                'reported_p': rep_p, 'op': op, 'computed_p': round(comp, 5),
                'consistent': consistent, 'decision_error': decision_error,
            })
    return results

# ════════════════════════════════════════════════════════════════════════
# القسم 3: GRIM و GRIMMER
# ════════════════════════════════════════════════════════════════════════

def grim(mean_str, n, items=1):
    """
    GRIM: هل المتوسط المذكور ممكن مع N (وعدد البنود items لمقياس مركّب)؟
    يصحّ فقط لمقاييس مكوَّنة من أعداد صحيحة. يرجّع (possible, nearest).
    """
    mean = float(mean_str.replace(',', '.'))
    d = len(mean_str.split('.')[1]) if '.' in mean_str else 0
    granularity = n * items
    # المجموع الصحيح المرشَّح
    k = round(mean * granularity)
    for cand in (k - 1, k, k + 1):
        recon = cand / granularity
        if round(recon, d) == round(mean, d):
            return True, round(recon, d)
    # أقرب قيمة ممكنة
    nearest = round(k / granularity, d)
    return False, nearest

def grimmer(mean_str, sd_str, n, items=1):
    """
    GRIMMER: هل الانحراف المعياري المذكور ممكن مع المتوسط وN؟
    يفحص وجود مجموع مربّعات صحيح يعيد إنتاج (mean, sd) بدقّتهما.
    يرجّع (possible, note). يصحّ لبيانات صحيحة القيم.
    """
    mean = float(mean_str.replace(',', '.'))
    sd = float(sd_str.replace(',', '.'))
    dsd = len(sd_str.split('.')[1]) if '.' in sd_str else 0
    gran = n * items
    ksum = round(mean * gran)          # مجموع القيم (صحيح)
    # التباين العيّني (n-1): var = (SS - (sum^2)/N) / (N-1)
    if n < 2:
        return True, 'N<2 — يتعذّر الفحص'
    # مجموع المربّعات المطلوب من الـ SD المذكور
    var = sd * sd
    ss_needed = var * (n - 1) + (ksum * ksum) / gran  # SS بوحدة (item)^2 تقريباً
    # يجب أن يكون مجموع المربّعات (بقيَم صحيحة) عدداً صحيحاً
    ss_round = round(ss_needed)
    if ss_round < 0:
        return False, 'مجموع مربّعات سالب — مستحيل'
    # أعد اشتقاق SD من أقرب SS صحيح وقارن بالدقّة المذكورة
    for cand in (ss_round - 1, ss_round, ss_round + 1):
        if cand < 0:
            continue
        var_recon = (cand - (ksum * ksum) / gran) / (n - 1)
        if var_recon < 0:
            continue
        sd_recon = math.sqrt(var_recon)
        if round(sd_recon, dsd) == round(sd, dsd):
            return True, f'SS≈{cand}'
    return False, f'لا مجموع مربّعات صحيح يعيد SD={sd} (أقرب SS={ss_round})'

# ════════════════════════════════════════════════════════════════════════
# القسم 4: جدول 2×2  و  t من الإحصاءات الوصفية
# ════════════════════════════════════════════════════════════════════════

def audit_2x2(a, b, c, d):
    """يعيد اشتقاق OR/RR/χ² وفترة ثقة OR من خلايا الجدول."""
    out = {'cells': [a, b, c, d]}
    if 0 in (b, c):
        aa, bb, cc, dd = a + .5, b + .5, c + .5, d + .5  # تصحيح هالدن
        out['haldane'] = True
    else:
        aa, bb, cc, dd = a, b, c, d
        out['haldane'] = False
    out['OR'] = round((aa * dd) / (bb * cc), 4)
    se = math.sqrt(1/aa + 1/bb + 1/cc + 1/dd)
    lo = math.exp(math.log(out['OR']) - 1.96 * se)
    hi = math.exp(math.log(out['OR']) + 1.96 * se)
    out['OR_CI95'] = [round(lo, 4), round(hi, 4)]
    r1, r2 = a + b, c + d
    if r1 and r2 and (a + c):
        out['RR'] = round((a / r1) / (c / r2), 4) if (c / r2) else None
    n = a + b + c + d
    e_a = (a + b) * (a + c) / n
    e_b = (a + b) * (b + d) / n
    e_c = (c + d) * (a + c) / n
    e_d = (c + d) * (b + d) / n
    chi2 = sum((o - e) ** 2 / e for o, e in [(a, e_a), (b, e_b), (c, e_c), (d, e_d)] if e)
    out['chi2'] = round(chi2, 4)
    out['chi2_p'] = round(p_from_chi2(chi2, 1), 5)
    # تصحيح ييتس
    chi2y = sum((abs(o - e) - 0.5) ** 2 / e for o, e in [(a, e_a), (b, e_b), (c, e_c), (d, e_d)] if e)
    out['chi2_yates'] = round(chi2y, 4)
    out['chi2_yates_p'] = round(p_from_chi2(chi2y, 1), 5)
    return out

def t_from_desc(m1, sd1, n1, m2, sd2, n2, welch=True):
    """يعيد اشتقاق t (وp) من الإحصاءات الوصفية لمجموعتين."""
    if welch:
        se = math.sqrt(sd1**2 / n1 + sd2**2 / n2)
        df = (sd1**2/n1 + sd2**2/n2) ** 2 / (
            (sd1**2/n1)**2/(n1-1) + (sd2**2/n2)**2/(n2-1))
    else:
        sp2 = ((n1-1)*sd1**2 + (n2-1)*sd2**2) / (n1 + n2 - 2)
        se = math.sqrt(sp2 * (1/n1 + 1/n2))
        df = n1 + n2 - 2
    t = (m1 - m2) / se
    return {'t': round(t, 4), 'df': round(df, 2), 'p': round(p_from_t(t, df), 5),
            'method': 'Welch' if welch else 'pooled'}

# ════════════════════════════════════════════════════════════════════════
# القسم 5: p-curve والمقارنات المتعدّدة
# ════════════════════════════════════════════════════════════════════════

def collect_pvalues(text):
    """يجمع كل قيم p الصريحة (op '=') لتحليل التوزيع."""
    ps = []
    for m in re.finditer(r'\bp\s*=\s*(%s)' % _NUM, text, re.I):
        try:
            v = float(m.group(1).replace(',', '.'))
            if 0 < v <= 1:
                ps.append(v)
        except Exception:
            pass
    return ps

def p_curve(ps, alpha=0.05):
    sig = [p for p in ps if p < alpha]
    bins = {'<.01': 0, '.01-.02': 0, '.02-.03': 0, '.03-.04': 0, '.04-.05': 0}
    for p in sig:
        if p < .01: bins['<.01'] += 1
        elif p < .02: bins['.01-.02'] += 1
        elif p < .03: bins['.02-.03'] += 1
        elif p < .04: bins['.03-.04'] += 1
        else: bins['.04-.05'] += 1
    just_below = sum(1 for p in ps if 0.045 <= p < 0.05)
    return {'n_significant': len(sig), 'bins': bins, 'p_045_to_05': just_below,
            'enough_for_shape': len(sig) >= 5}

def count_tests_and_correction(text):
    n_p = len(re.findall(r'\bp\s*(?:<|>|=|≤|≥)\s*%s' % _NUM, text, re.I))
    correction = bool(re.search(
        r'bonferroni|بونفيرون|holm|هولم|FDR|Benjamini|بنجاميني|tukey|توكي|šidák|sidak|شيداك|تصحيح.*مقارن|multiple\s+compar',
        text, re.I))
    return {'n_pvalues': n_p, 'correction_mentioned': correction,
            'flag': (n_p >= 12 and not correction)}

# ════════════════════════════════════════════════════════════════════════
# القسم 6: قراءة المدخلات (docx / txt)
# ════════════════════════════════════════════════════════════════════════

def read_docx_text(path):
    with zipfile.ZipFile(path) as z:
        names = [n for n in z.namelist()
                 if n == 'word/document.xml' or re.match(r'word/(header|footer)\d*\.xml', n)]
        chunks = []
        for n in names:
            xml = z.read(n).decode('utf-8', 'ignore')
            xml = re.sub(r'</w:p>', '\n', xml)
            xml = re.sub(r'</w:tc>', '\t', xml)
            texts = re.findall(r'<w:t\b[^>]*>(.*?)</w:t>', xml, re.S)
            chunks.append(unescape(''.join(texts)))
    return '\n'.join(chunks)

def load_text(path):
    if path.lower().endswith('.docx'):
        return read_docx_text(path)
    with open(path, encoding='utf-8') as f:
        return f.read()

# ════════════════════════════════════════════════════════════════════════
# القسم 7: التجميع والإخراج
# ════════════════════════════════════════════════════════════════════════

def audit_text(text):
    sc = run_statcheck(text)
    report = {
        'statcheck': sc,
        'statcheck_summary': {
            'n_checked': len(sc),
            'n_inconsistent': sum(1 for r in sc if not r['consistent']),
            'n_decision_errors': sum(1 for r in sc if r['decision_error']),
        },
        'p_curve': p_curve(collect_pvalues(text)),
        'multiple_comparisons': count_tests_and_correction(text),
    }
    return report

def human_report(rep):
    L = []
    L.append('═' * 56)
    L.append('📊 تقرير التدقيق الإحصائي الحتمي (stat_audit)')
    L.append('═' * 56)
    s = rep['statcheck_summary']
    L.append(f"\n① statcheck — أُعيد فحص {s['n_checked']} إحصاءة:")
    if s['n_checked'] == 0:
        L.append('   لم يُعثر على إحصاءات بصيغة APA سطرية. قد تكون في جداول — راجعها يدوياً.')
    for r in rep['statcheck']:
        if not r['consistent']:
            mark = '🔴 تعارض قرار' if r['decision_error'] else '🟠 تعارض'
            L.append(f"   {mark}: {r['excerpt']}")
            L.append(f"      المُبلَّغ p{r['op']}{r['reported_p']} · المحسوب p={r['computed_p']}")
    if s['n_inconsistent'] == 0 and s['n_checked']:
        L.append('   ✓ كل الإحصاءات المفحوصة متّسقة داخلياً.')
    pc = rep['p_curve']
    L.append(f"\n② مدرّج p الدالّة (n={pc['n_significant']}):")
    if pc['enough_for_shape']:
        L.append('   ' + ' | '.join(f"{k}:{v}" for k, v in pc['bins'].items()))
        if pc['p_045_to_05'] >= 3:
            L.append(f"   🟠 {pc['p_045_to_05']} قيمة p في [.045, .05) — قرينة تستدعي مراجعة (لا حكم).")
    else:
        L.append('   عدد القيم أقلّ من أن يُشخّص شكل التوزيع (يحتاج ≥5).')
    mc = rep['multiple_comparisons']
    L.append(f"\n③ المقارنات المتعدّدة: {mc['n_pvalues']} قيمة p · "
             f"تصحيح مذكور؟ {'نعم' if mc['correction_mentioned'] else 'لا'}")
    if mc['flag']:
        L.append('   🟠 اختبارات كثيرة بلا ذكر تصحيح — تحقّق من خطر التضخّم (راية لا حكم).')
    L.append('\n' + '─' * 56)
    L.append('⚠️ حدود: يفحص هذا السكربت اتساق الأرقام المُبلَّغ عنها فقط،')
    L.append('   لا يُعيد التحليل على بيانات خام ولا يُثبت تلاعباً. القرائن')
    L.append('   تُعرَض على المُحكِّم ليبني حكمه المُسنَد.')
    L.append('═' * 56)
    return '\n'.join(L)

# ════════════════════════════════════════════════════════════════════════
# القسم 8: الفحص الذاتي
# ════════════════════════════════════════════════════════════════════════

def self_test():
    ok = True
    def check(name, cond):
        nonlocal ok
        ok = ok and cond
        print(f"  {'✓' if cond else '✗'} {name}")

    print("statcheck:")
    # t(28)=2.20, p=.036 صحيح (p الحقيقي ≈ .0362)
    r = run_statcheck("t(28) = 2.20, p = .036")[0]
    check("t صحيح يُعلَّم متّسقاً", r['consistent'])
    # t(28)=2.20 لكن p=.001 خطأ فادح يقلب القرار؟ (.036 vs .001 كلاهما دالّ) → تعارض بلا قلب قرار
    r = run_statcheck("t(28) = 2.20, p = .001")[0]
    check("t متعارض يُكشف", not r['consistent'])
    # تعارض قرار: t(28)=1.10, p=.03 (الحقيقي ≈.28 غير دالّ، المُبلَّغ دالّ)
    r = run_statcheck("t(28) = 1.10, p = .03")[0]
    check("تعارض قرار يُكشف", r['decision_error'])
    # F
    r = run_statcheck("F(2, 45) = 3.20, p = .05")[0]
    check("F يُفحص", r['computed_p'] > 0)
    # chi2
    r = run_statcheck("χ²(1) = 3.84, p = .05")[0]
    check("χ² عند 3.84 ≈ .05", abs(r['computed_p'] - 0.05) < 0.005)

    print("GRIM:")
    p, near = grim("5.19", 28)   # 5.19*28=145.32 → غير ممكن
    check("متوسط مستحيل يُكشف", p is False)
    p, near = grim("5.18", 28)   # 145.04→145/28=5.178→5.18 ممكن
    check("متوسط ممكن يُقبل", p is True)

    print("2×2:")
    o = audit_2x2(30, 10, 15, 45)
    check("OR محسوب صحيح", abs(o['OR'] - 9.0) < 0.01)

    print("t-from-desc:")
    d = t_from_desc(10, 2, 30, 8, 2.5, 30)
    check("t من الوصف موجب", d['t'] > 0)

    print("توزيع p:")
    pc = p_curve([.001, .002, .01, .03, .048, .049, .2])
    check("عدّ الدالّة", pc['n_significant'] == 6)

    print("\n" + ("✅ كل الفحوص نجحت" if ok else "❌ فشل فحص"))
    return 0 if ok else 1

# ════════════════════════════════════════════════════════════════════════

def main():
    ap = argparse.ArgumentParser(description="التدقيق الإحصائي الحتمي لمِحَكّ التحليل والنتائج.")
    ap.add_argument("input", nargs='?', help="ملف .docx أو .txt للبحث")
    ap.add_argument("--json", help="اكتب التقرير المهيكل إلى مسار")
    ap.add_argument("--self-test", action="store_true", help="افحص السكربت على أمثلة معروفة")
    # فحوص مقصودة (تُستدعى بأرقام يوفّرها المُحكِّم بعد قراءة الجدول):
    ap.add_argument("--grim", metavar="MEAN,N[,ITEMS]", help="فحص GRIM لمتوسط مع حجم عيّنة")
    ap.add_argument("--grimmer", metavar="MEAN,SD,N[,ITEMS]", help="فحص GRIMMER لمتوسط وانحراف")
    ap.add_argument("--cells", metavar="a,b,c,d", help="إعادة اشتقاق OR/RR/χ² من جدول 2×2")
    ap.add_argument("--desc", metavar="M1,SD1,N1,M2,SD2,N2", help="إعادة اشتقاق t من إحصاءات وصفية")
    args = ap.parse_args()

    if args.self_test:
        sys.exit(self_test())

    did = False
    if args.grim:
        p = args.grim.split(','); items = int(p[2]) if len(p) > 2 else 1
        ok, near = grim(p[0].strip(), int(p[1]), items)
        print(f"GRIM: متوسط {p[0]} على N={p[1]} → {'✓ ممكن' if ok else '🔴 مستحيل'} (أقرب ممكن {near})")
        did = True
    if args.grimmer:
        p = args.grimmer.split(','); items = int(p[3]) if len(p) > 3 else 1
        ok, note = grimmer(p[0].strip(), p[1].strip(), int(p[2]), items)
        print(f"GRIMMER: M={p[0]} SD={p[1]} N={p[2]} → {'✓ ممكن' if ok else '🔴 مستحيل'} — {note}")
        did = True
    if args.cells:
        a, b, c, d = [int(x) for x in args.cells.split(',')]
        print("2×2:", json.dumps(audit_2x2(a, b, c, d), ensure_ascii=False))
        did = True
    if args.desc:
        m1, sd1, n1, m2, sd2, n2 = [float(x) for x in args.desc.split(',')]
        print("t من الوصف:", json.dumps(t_from_desc(m1, sd1, int(n1), m2, sd2, int(n2)), ensure_ascii=False))
        did = True
    if did and not args.input:
        return

    if not args.input:
        ap.error("مطلوب ملف إدخال، أو فحص مقصود (--grim/--cells/...)، أو --self-test.")

    text = load_text(args.input)
    rep = audit_text(text)
    if args.json:
        with open(args.json, 'w', encoding='utf-8') as f:
            json.dump(rep, f, ensure_ascii=False, indent=2)
        print(f"✓ كُتب التقرير المهيكل: {args.json}")
    print(human_report(rep))

if __name__ == "__main__":
    main()
