#!/usr/bin/env perl

$in = $ARGV[0];
$dem = $ARGV[1];
$out = $ARGV[2];

$lon_w = 143.96;
$lon_e = 144.06;
$lat_s = 43.34;
$lat_n = 43.42;
$size_x = 15.0;
$symbol = "c0.35";
$annot_x = "a0.02";
$annot_y = "a0.02";
$cpt = "likelihood.cpt";
$cpt_x = 0.0;
$cpt_y = -1.5;
$cpt_len = $size_x;
$cpt_width = 0.3;


system "gmt set GMT_HISTORY false";
system "gmt set FORMAT_GEO_MAP ddd.xx";

system "cat /dev/null | gmt psxy -JX1/1 -R0/1/0/1 -Sc0.1 -K -P -X3c -Y5c > $out";
system "gmt psbasemap -JM$size_x -R$lon_w/$lon_e/$lat_s/$lat_n -Bx${annot_x} -By${annot_y} -BWSen -O -K -P >> $out";
system "gmt grdcontour $dem -JM$size_x -R$lon_w/$lon_e/$lat_s/$lat_n -C100 -W0.8p,dimgray -O -K -P >> $out";

open OUT, " | gmt psxy -JM$size_x -R$lon_w/$lon_e/$lat_s/$lat_n -S$symbol -W0.5p,black -C$cpt -O -K -P >> $out";
open IN, "<", $in;
while(<IN>){
  chomp $_;
  $_ =~ s/^\s*(.*?)\s*$/$1/;
  @tmp = split /\s+/, $_;
  print OUT "$tmp[0] $tmp[1] $tmp[3]\n";
}
close IN;
close OUT;


system "gmt psscale -Dx$cpt_x/$cpt_y+w$cpt_len/${cpt_width}+h -C$cpt -B+l\"Likelihood\" -Q -O -K -P >> $out";

system "cat /dev/null | gmt psxy -JX1/1 -R0/1/0/1 -Sc0.1 -O -P >> $out";

unlink "gmt.conf";
unlink "gmt.history";

