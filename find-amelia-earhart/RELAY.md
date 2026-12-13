# Was the northwest story a measured bearing?

The [Bellarts microfilm, part 9, PDF p 17](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/BLRTS_ZZ_2210B_Reference_Microfilm_Papers_of_Lt_L_G_Bellarts_USCG_Relating_to_the_Last_Flight_and_Disappearance_of_Amelia_Earhart,_July_2_1937_part_09_of_11.pdf#page=17) contains a marked-up July 2 UNIPRESS story under James Christian Kamakaiwi's name. This is a useful early record of what a person on Howland was said to have heard. It describes **two communications**, a northwest indication attributed to a direction finder and later a recall because the aircraft was believed down. The report puts the waiting group near the west end of the east-west runway. The government house is a relay point in the story. [Jacobson MSG8 p 36](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG8.PDF#page=36) transcribes the dispatch. Count those as one source. The copy has edits, including clock labels, and is press material. Authorship of every phrase is uncertain.

## Test the chronology

Run `python relay.py`. Pair the story with [Itasca's July 2 deck log p 7](https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf#page=7).

| Event | Story | Ship | Story ahead |
|---|---:|---:|---:|
| 100-mile report | 07:45 | 06:45 | 60 min |
| Search departure | 11:37 | 10:40 | 57 min |

Relay delay, rounding and use of different event definitions are possible. The best constant lead in the minimax sense is 58½ minutes, with 1½ minutes of mismatch. The explicitly labeled 07:45 HST fits a one-hour lead. In this bracket **08:30 is 07:30–33 ship time**. That is the narrative marker *before* a wait, not the time of a bearing. The later recall is logged by the [ship's report p 22](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_92_A4-3EarhartSearchReport.pdf#page=22) at 09:00, with return at 09:12. This leaves up to 90 minutes from marker to recall. It is impossible to pin the northwest message to a single Earhart call from the narrative.

An earlier test in Wonder R81 and R179 used radio event pairs. Here use only the two story anchors. If the [island radio transcript p 2](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Logs/HowlandRadioLog.pdf#page=2) entry at 09:26 and the 09:00 ship recall are required to denote the same event on the same respective clocks, the extra offset is only 26 minutes. The three offsets span 34 minutes so at least one residual must be ≥17 minutes for any common lead. The radio entry mentions belief the plane was down and recall. Even though the story distinguishes an earlier relay, the entry cannot simply be reassigned to it. Differences in clock practice, compilation or event identity remain live questions.

## Trace the measurement claim

1. [Navy search material pp 58–59](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_92_A4-3EarhartSearchReport.pdf#page=58), section B item 15, includes a semaphore report to Howland placing the plane northwest. Read the heading on the preceding page. This section collects rumors and assumptions. It does not specify a measured bearing. The same section includes the 19:28 closest-pass assumption (item 11). Independence from the press story is unknown.
2. [Black p 14](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1125/237_A1_6_Box3_Report_of_10th_Cruise_to_American_Equatorial_Islands_of_Jarvis_Howland_Baker.pdf#page=14) describes the blinker recall. The [island diary p 54](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1125/237_A1_6_Box3_Report_of_10th_Cruise_to_American_Equatorial_Islands_of_Jarvis_Howland_Baker.pdf#page=54) describes the return order and departure. These passages do not certify an instrument reading. Wigwag, semaphore and blinker should not be assumed to mean the same message or method.
3. [Howland p 2](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Logs/HowlandRadioLog.pdf#page=2) records unsuccessful attempts at 07:17 and 07:47 island time. [Thompson pp 44–45](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf#page=44) discusses no signal on the ship's 500 kHz watch and the island operator reporting failure on 3105. [Page 52](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf#page=52) explains the northward inference with strength and presumed Baker visibility. [Page 93](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf#page=93) answers an east-versus-west query by denying an Earhart bearing from Howland, distinguishing a later carrier.

The archive supports circulation of a northwest interpretation. Do not fit either a bearing angle or a time-stamped northwest position to these passages. A surviving visual-signal log with the exact sent text and time would help decide whether the instrument attribution was present before the story was written.

For scans install pypdfium2 and Pillow, then run `python sources.py --render readings press deck search island th cruise` with curl available. Files are hash checked. Read the images, especially the corrected typescript and the section boundary.

