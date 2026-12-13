import Std
/- Mikita Aharodni, 13 December 2026.
   The residue computation at each chosen prime. No assertion about rank. -/
namespace Disks
set_option maxHeartbeats 6000000
set_option maxRecDepth 9000

def check (p : Nat) (xs : List (Int × Int)) : Bool :=
  let sq := (List.range p).foldl (fun m u => m ||| (1 <<< ((u*u)%p))) (0:Nat)
  let c := xs.map fun (a,b) => (((a*b) % (p:Int)).toNat, ((b*b) % (p:Int)).toNat)
  c.all (fun (_,b) => b != 0) &&
  c.any (fun (t,_) => t != 0 && sq.testBit t) &&
  c.any (fun (t,_) => !(sq.testBit t)) &&
  (List.range p).all (fun u => u == 0 || c.any fun (t,v) => !(sq.testBit ((v+t*u)%p)))

theorem S0101 : check 79 [(-16588,9),(-1196,99),(-1026,143),(-740,143),(-680,1287),(-6292,19881)] = true := by decide +kernel
theorem S0104 : check 31 [(-47600,27),(-220759,8640),(-17157,2645),(-86505,33856),(-114000,160801),(-14911,77760)] = true := by decide +kernel
theorem S0282 : check 67 [(-41760,91),(-262105,31668),(-7007,1740),(-6048,1885),(-725,1092),(-221,3045)] = true := by decide +kernel
theorem S0309 : check 53 [(-21888,55),(-21175,684),(-34528,9405),(-55,76),(-247,495),(-153,4180)] = true := by decide +kernel
theorem S0328 : check 41 [(-1485,4),(-4165,36),(-12685,1764),(-4301,2205),(-416,2205),(-2009,100820)] = true := by decide +kernel
theorem S0395 : check 43 [(-1428,5),(-35,4),(-4524,875),(-4929,3500),(-220,343),(-9,140)] = true := by decide +kernel
theorem S0435 : check 23 [(-1005,4),(-4284,125),(-146372,9375),(-11935,4332),(-107,1500),(-780,19321)] = true := by decide +kernel
theorem S0630 : check 23 [(-261,2),(-5203,696),(-194769,39208),(-76096,61347),(-10304,14703),(-1521,28072)] = true := by decide +kernel
theorem S0662 : check 43 [(-969,8),(-392,19),(-2958,931),(-1368,2401),(-2139,7448),(-11,152)] = true := by decide +kernel
theorem S0720 : check 29 [(-25979116,250173),(-2233,212),(-151491340,93610773),(-2809,2772),(-1195425,5225588),(-540,4081)] = true := by decide +kernel
theorem S0722 : check 139 [(-5355,52),(-364,15),(-101956,34125),(-3861,6860),(-8217,45500),(-20,273)] = true := by decide +kernel
theorem S0870 : check 43 [(-51200,693),(-10989,280),(-11825,2016),(-19035,9856),(-497,990),(-9163,92160)] = true := by decide +kernel
theorem S0941 : check 31 [(-3072,49),(-326585,55488),(-305,147),(-52577,49152),(-16995,18496),(-3,16)] = true := by decide +kernel
theorem S0997 : check 23 [(-1521,28),(-36421,2028),(-483,169),(-1312,2541),(-63,484),(-1147,14196)] = true := by decide +kernel
theorem S1026 : check 239 [(-1225,24),(-1216,105),(-410872,79935),(-286,105),(-22725,298424),(-9,280)] = true := by decide +kernel
theorem S1101 : check 43 [(-3840,91),(-273,40),(-237069,37570),(-385,104),(-19055,210392),(-39,1120)] = true := by decide +kernel
theorem S1117 : check 83 [(-288,7),(-152,21),(-735,512),(-5995,10752),(-28305,57344),(-1274,15987)] = true := by decide +kernel
theorem S1190 : check 29 [(-756,23),(-575,28),(-651755860,34289343),(-2053402740,350983927),(-7,828),(375889,12985308)] = true := by decide +kernel
theorem S1262 : check 43 [(-759,28),(-148896,8575),(-1056,175),(-343,275),(-3741,7700),(-125,308)] = true := by decide +kernel
theorem S1331 : check 127 [(-8415,364),(-23075,2268),(-247,140),(-279,455),(-17248,47385),(-78208,229635)] = true := by decide +kernel
theorem S1406 : check 31 [(-8833,444),(-41548,5439),(-3589,1452),(-1332,2401),(-1764,4477),(-2139,7252)] = true := by decide +kernel
theorem S1410 : check 23 [(-2182815,111104),(-164395,11904),(-31624,3255),(-113832,64715),(2470,52731),(1519,30720)] = true := by decide +kernel
theorem S1553 : check 47 [(-32448,2255),(-11767,1430),(-10472000,6102317),(-7284771,11275000),(-11253,21320),(10009125,147439864)] = true := by decide +kernel
theorem S1557 : check 61 [(-975,68),(-93265536,7044845),(-1108640,94299),(-476,195),(55,2652),(51612,744185)] = true := by decide +kernel
theorem S1572 : check 107 [(-15125,1092),(-23868,1925),(-3393,308),(-6076,10725),(-4921,42900),(644,10725)] = true := by decide +kernel
theorem S1622 : check 61 [(-38,3),(-9367,2904),(-10285,4104),(-135,152),(-4160,6897),(-2077,4104)] = true := by decide +kernel
theorem S1655 : check 41 [(-60610,5103),(-88245,11704),(-38808,10051),(-116071,49896),(53320,773927),(10829,135432)] = true := by decide +kernel
theorem S1727 : check 59 [(-76626,7163),(-1739507,335400),(-48973431,27825800),(-7919688,7700225),(11375,568632),(1247000,13907829)] = true := by decide +kernel
theorem S1819 : check 83 [(-1015,108),(-2528,375),(-81,20),(-4403,7260),(19040,320787),(193,1815)] = true := by decide +kernel
theorem S2175 : check 23 [(-37791,5600),(-297143,48750),(-9984,2975),(-4375,5304),(-23091,49504),(2737,31200)] = true := by decide +kernel
theorem S2203 : check 43 [(-6560,1001),(-4032,715),(-195,77),(-2067,1540),(-17787,43940),(55,364)] = true := by decide +kernel
theorem S2325 : check 31 [(-38171,6528),(-558,119),(-424,357),(-85211,104448),(-73304,198147),(153,896)] = true := by decide +kernel
theorem S2424 : check 43 [(-3025,588),(-35872,9075),(-4288,3675),(-37,75),(-25,108),(2349,12100)] = true := by decide +kernel
theorem S2491 : check 23 [(-162393,33620),(-512,125),(-57,20),(-125,64),(-33,80),(27807,134480)] = true := by decide +kernel
theorem S2591 : check 43 [(-650,153),(-1924,765),(-2268,1105),(-1672,1105),(-50864,47385),(136,585)] = true := by decide +kernel
theorem S2652 : check 61 [(-330768986,82134565),(-1105,288),(-9328648,3403125),(-1533853152,765208205),(184,765),(135,544)] = true := by decide +kernel
theorem S2676 : check 37 [(-258,65),(-2087800,635209),(-39273,38440),(-60088,62465),(15,104),(3198195,13665992)] = true := by decide +kernel
theorem S2688 : check 29 [(-553195300,141063129),(-1323,340),(-2300,1071),(-492364268,381381035),(187,1260),(10889019,45983980)] = true := by decide +kernel
theorem S2852 : check 127 [(-27375,8192),(-3198,1225),(-21413,13824),(-424,675),(15200,59643),(3441,12800)] = true := by decide +kernel
theorem S2859 : check 113 [(-1144,345),(-3864,1445),(-1365,736),(-110,69),(-207,160),(665,2208)] = true := by decide +kernel
theorem S2973 : check 73 [(-3680,1269),(-235,108),(-891,940),(68,705),(2132,6345),(27260,79707)] = true := by decide +kernel
theorem S3069 : check 167 [(-2967,1156),(-52,25),(-548,289),(-4983,3844),(33,100),(348,961)] = true := by decide +kernel
theorem S3098 : check 103 [(-35043600,13985033),(-357,190),(-304,255),(35834,245055),(218400,597227),(221,570)] = true := by decide +kernel
theorem S3203 : check 109 [(-1287,575),(-23,12),(-112125,75076),(-2641,6900),(192,575),(119,276)] = true := by decide +kernel
theorem S3266 : check 151 [(-104328,49729),(-4669,2592),(-202,161),(28917,389344),(632,1449),(3157,6624)] = true := by decide +kernel
theorem S3268 : check 41 [(-2924,1395),(-9020,4743),(-403,340),(-251379,792020),(4292,23715),(855,2108)] = true := by decide +kernel
theorem S3279 : check 109 [(-350,169),(-54075,29768),(-48024,29575),(-8184,8575),(21,200),(3776,8575)] = true := by decide +kernel
theorem S3338 : check 313 [(-45864,23273),(-731,392),(-30,17),(-744,833),(10829,22472),(69,136)] = true := by decide +kernel
theorem S3348 : check 31 [(-19019,9792),(-3248,1989),(-799,832),(-13923,27889),(6417,14144),(10064,19773)] = true := by decide +kernel
theorem S3416 : check 47 [(-6820,3731),(-501501,275684),(-615,364),(1015,2132),(18568572,35319739),(156,287)] = true := by decide +kernel
theorem S3425 : check 137 [(-38,21),(-385,216),(-14335,8232),(27,56),(448,867),(8680,15987)] = true := by decide +kernel
theorem S3457 : check 37 [(-181808800736923360,103234096766200689),(-55,36),(-27,20),(1472041960599823717,3004892616524890580),(5,9),(16496323485300585792,29072855521122340205)] = true := by decide +kernel
theorem S3477 : check 29 [(-54908,31875),(-132804,97997),(-425,636),(-53,204),(1197,3604),(1972,3975)] = true := by decide +kernel
theorem S3522 : check 31 [(-157466925,95447456),(-40704,25025),(-80184104,50367409),(2594982,4621925),(2625,4576),(3289,5600)] = true := by decide +kernel
theorem S3568 : check 149 [(-81536,51483),(-153,112),(-155,336),(69445,177744),(105840,175561),(13,21)] = true := by decide +kernel
theorem S3579 : check 53 [(-93568,59675),(-5775,4216),(-4554,3689),(-125333,261800),(744,1309),(42483,68200)] = true := by decide +kernel
theorem S3622 : check 59 [(-7392,4901),(-845,609),(-42427,33708),(352,609),(8555,14196),(12915,19604)] = true := by decide +kernel
theorem S3770 : check 47 [(-3672,2755),(-403448,308655),(-260300,219501),(59508,149645),(1838,2755),(3700,4959)] = true := by decide +kernel
theorem S3801 : check 107 [(-231805,180336),(-481,432),(-135,208),(2387,11271),(143,192),(5120,6591)] = true := by decide +kernel
theorem S3969 : check 53 [(-5863,5400),(-17864,16875),(-664,825),(1605582,2002225),(50323,59400),(81,88)] = true := by decide +kernel
theorem S4013 : check 167 [(-5499,5225),(-741,1100),(52896,171875),(625,836),(253011,282796),(1771,1900)] = true := by decide +kernel
theorem S4014 : check 109 [(-1451228800,1381447953),(-209,204),(-5888480,6140859),(153731204,247502667),(476,513),(1215,1292)] = true := by decide +kernel
theorem S4045 : check 43 [(-2886793120,2812936923),(-209,204),(-5317596,5209667),(476,513),(1215,1292),(342224960,351282123)] = true := by decide +kernel
theorem S4120 : check 103 [(-234395,188784),(-96944,82593),(-34580,36501),(-805,912),(1539,2576),(2852,3591)] = true := by decide +kernel
theorem S4124 : check 23 [(-1925,663),(-51051,19220),(-4437,2860),(-416,2805),(2775,9724),(87584,259545)] = true := by decide +kernel
theorem S4148 : check 71 [(-4199,2520),(-8554,5445),(-5512,4235),(-6655,6552),(6615,12584),(2456,4095)] = true := by decide +kernel
end Disks
#check Disks.S0101
#print axioms Disks.S0101
#check Disks.S0104
#print axioms Disks.S0104
#check Disks.S0282
#print axioms Disks.S0282
#check Disks.S0309
#print axioms Disks.S0309
#check Disks.S0328
#print axioms Disks.S0328
#check Disks.S0395
#print axioms Disks.S0395
#check Disks.S0435
#print axioms Disks.S0435
#check Disks.S0630
#print axioms Disks.S0630
#check Disks.S0662
#print axioms Disks.S0662
#check Disks.S0720
#print axioms Disks.S0720
#check Disks.S0722
#print axioms Disks.S0722
#check Disks.S0870
#print axioms Disks.S0870
#check Disks.S0941
#print axioms Disks.S0941
#check Disks.S0997
#print axioms Disks.S0997
#check Disks.S1026
#print axioms Disks.S1026
#check Disks.S1101
#print axioms Disks.S1101
#check Disks.S1117
#print axioms Disks.S1117
#check Disks.S1190
#print axioms Disks.S1190
#check Disks.S1262
#print axioms Disks.S1262
#check Disks.S1331
#print axioms Disks.S1331
#check Disks.S1406
#print axioms Disks.S1406
#check Disks.S1410
#print axioms Disks.S1410
#check Disks.S1553
#print axioms Disks.S1553
#check Disks.S1557
#print axioms Disks.S1557
#check Disks.S1572
#print axioms Disks.S1572
#check Disks.S1622
#print axioms Disks.S1622
#check Disks.S1655
#print axioms Disks.S1655
#check Disks.S1727
#print axioms Disks.S1727
#check Disks.S1819
#print axioms Disks.S1819
#check Disks.S2175
#print axioms Disks.S2175
#check Disks.S2203
#print axioms Disks.S2203
#check Disks.S2325
#print axioms Disks.S2325
#check Disks.S2424
#print axioms Disks.S2424
#check Disks.S2491
#print axioms Disks.S2491
#check Disks.S2591
#print axioms Disks.S2591
#check Disks.S2652
#print axioms Disks.S2652
#check Disks.S2676
#print axioms Disks.S2676
#check Disks.S2688
#print axioms Disks.S2688
#check Disks.S2852
#print axioms Disks.S2852
#check Disks.S2859
#print axioms Disks.S2859
#check Disks.S2973
#print axioms Disks.S2973
#check Disks.S3069
#print axioms Disks.S3069
#check Disks.S3098
#print axioms Disks.S3098
#check Disks.S3203
#print axioms Disks.S3203
#check Disks.S3266
#print axioms Disks.S3266
#check Disks.S3268
#print axioms Disks.S3268
#check Disks.S3279
#print axioms Disks.S3279
#check Disks.S3338
#print axioms Disks.S3338
#check Disks.S3348
#print axioms Disks.S3348
#check Disks.S3416
#print axioms Disks.S3416
#check Disks.S3425
#print axioms Disks.S3425
#check Disks.S3457
#print axioms Disks.S3457
#check Disks.S3477
#print axioms Disks.S3477
#check Disks.S3522
#print axioms Disks.S3522
#check Disks.S3568
#print axioms Disks.S3568
#check Disks.S3579
#print axioms Disks.S3579
#check Disks.S3622
#print axioms Disks.S3622
#check Disks.S3770
#print axioms Disks.S3770
#check Disks.S3801
#print axioms Disks.S3801
#check Disks.S3969
#print axioms Disks.S3969
#check Disks.S4013
#print axioms Disks.S4013
#check Disks.S4014
#print axioms Disks.S4014
#check Disks.S4045
#print axioms Disks.S4045
#check Disks.S4120
#print axioms Disks.S4120
#check Disks.S4124
#print axioms Disks.S4124
#check Disks.S4148
#print axioms Disks.S4148
