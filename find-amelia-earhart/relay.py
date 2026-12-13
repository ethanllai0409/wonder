"""Can the printed times in the shore press story share an offset?
All numbers are minutes. This is a consistency check on readings, not a clock calibration.
"""
def m(hhmm):return hhmm//100*60+hhmm%100
def fmt(minutes):return f'{minutes//60:02d}:{minutes%60:02d}'
def fit(a):
    return (min(a)+max(a))/2,(max(a)-min(a))/2
anchors=[m(745)-m(645),m(1137)-m(1040)]
recall=m(926)-m(900)
print('island leads per anchor',anchors,'minimax lead and maximum error',fit(anchors))
print('if including 09:26 as 09:00',recall,fit(anchors+[recall]))
for ahead in (57,60):
    print('offset',ahead,'08:30 story marker on ship',fmt(m(830)-ahead),
          '09:26 radio entry on ship',fmt(m(926)-ahead),
          'minutes before final call',m(843)-m(926)+ahead)
print('maximum delay from 08:30 marker to 09:00 recall across offset bracket',
      m(900)-m(830)+max(anchors))
assert anchors==[60,57] and fit(anchors+[recall])==(43.,17.)

