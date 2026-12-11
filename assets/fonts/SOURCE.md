# Fonts of the anniversary video

`scripts/anniv_video.py` (`ensure_fonts()`) writes `MontserratTNum-{Light,Regular,Medium,SemiBold}.ttf` here from the
installed static Montserrat (`~/Library/Fonts/Montserrat-*.ttf`, SIL Open Font License). The only change is that
the digits map to Montserrat's own tabular figures (its `tnum` feature), so numbers that change every frame do not
jitter; the family is renamed "Montserrat TNum", as the OFL asks for modified versions. The files are regenerated
when missing and are not committed. Bebas Neue (titles, header, date; tabular digits already) is used from
`~/Library/Fonts/BebasNeue-Regular.ttf`; Chinese subtitles use the system's Hiragino Sans GB.
