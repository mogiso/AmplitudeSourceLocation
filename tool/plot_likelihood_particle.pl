#!/usr/bin/env perl

$in = $ARGV[0];
$dem = $ARGV[1];
$out = $ARGV[2];

$lon_w = 143.96;
$lon_e = 144.06;
$lat_s = 43.34;
$lat_n = 43.42;
$depth_min = -1.5;
$depth_max = 2.0;
$size_x = 10.0;
$size_y = `echo $lon_w $lat_n | gmt mapproject -JM$size_x -R$lon_w/$lon_e/$lat_s/$lat_n`;
$size_z = 4.0;
(undef, $size_y) = split /\s+/, $size_y;
$symbol = "c0.25";
$annot_x = "a0.02";
$annot_y = "a0.02";
$annot_z = "a1";
$label_depth = "Depth (km)";
$cpt = "likelihood.cpt";
$cpt_x = 0.0;
$cpt_y = -($size_z + 2.5);
$cpt_len = $size_x;
$cpt_width = 0.3;

$dx = $size_x + 1.0;
$dy = $size_z + 1.25;

system "gmt set GMT_HISTORY false";
system "gmt set FORMAT_GEO_MAP ddd.xx";

system "cat /dev/null | gmt psxy -JX1/1 -R0/1/0/1 -Sc0.1 -K -P -X3c -Y15c > $out";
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
system "gmt psbasemap -JM$size_x -R$lon_w/$lon_e/$lat_s/$lat_n -Bx${annot_x} -By${annot_y} -BWSen -O -K -P >> $out";

system "gmt psscale -Dx$cpt_x/$cpt_y+w$cpt_len/${cpt_width}+h -C$cpt -B+l\"Likelihood\" -L -O -K -P >> $out";

system "cat /dev/null | gmt psxy -JX1/1 -R0/1/0/1 -Sc0.1 -O -K -P -Y-${dy}c >> $out";

open OUT, " | gmt psxy -JX$size_x/-$size_z -R$lon_w/$lon_e/$depth_min/$depth_max \\
                       -S$symbol -W0.5p,black -C$cpt -O -K -P >> $out";
open IN, "<", $in;
while(<IN>){
  chomp $_;
  $_ =~ s/^\s*(.*?)\s*$/$1/;
  @tmp = split /\s+/, $_;
  print OUT "$tmp[0] $tmp[2] $tmp[3]\n";
}
close IN;
close OUT;
system "gmt psbasemap -JX$size_x/-$size_z -R$lon_w/$lon_e/$depth_min/$depth_max \\
                      -By${annot_z}+l\"$label_depth\" -Bx${annot_x} -BWsen -O -K -P >> $out";


system "cat /dev/null | gmt psxy -JX1/1 -R0/1/0/1 -Sc0.1 -O -K -P -X${dx} -Y${dy}c >> $out";

open OUT, " | gmt psxy -JX$size_z/$size_y -R$depth_min/$depth_max/$lat_s/$lat_n \\
                       -S$symbol -W0.5p,black -C$cpt -O -K -P >> $out";
open IN, "<", $in;
while(<IN>){
  chomp $_;
  $_ =~ s/^\s*(.*?)\s*$/$1/;
  @tmp = split /\s+/, $_;
  print OUT "$tmp[2] $tmp[1] $tmp[3]\n";
}
close IN;
close OUT;
system "gmt psbasemap -JX$size_z/$size_y -R$depth_min/$depth_max/$lat_s/$lat_n \\
                      -Bx${annot_z}+l\"$label_depth\" -By${annot_y} -BwSen -O -K -P >> $out";

system "cat /dev/null | gmt psxy -JX1/1 -R0/1/0/1 -Sc0.1 -O -P >> $out";

unlink "gmt.conf";
unlink "gmt.history";

