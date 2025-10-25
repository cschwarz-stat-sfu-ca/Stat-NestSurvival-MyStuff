***********************************************************************************************************************************************
This program was initially created in April 2015 by Jim Rivers to evaluate nest juvenile survival for 
PSWS data collected during 2013-14 field seasons
***********************************************************************************************************************************************;
ods pdf file='analysis-2016-07-01.pdf' style=styles.printer;

dm 'log'    clear;
dm 'output' clear;
proc datasets kill; run; /* remove all temporary files when job starts again */

%let basedirectory=C:\Jim\Intensive Forest Management\Avian demography\Projects\White-crowned Sparrows\Demography\Data analysis;
%let basedirectory=;

PROC IMPORT OUT=WORK.a /* importing 2013-2014 juvenile survival data */
    		DATAFILE= "&basedirectory.PSWS post-fledging survival data_2013-2014_SAS import.xls"   
			/* file="PSWS post-fledging survival data_2013-2014_SAS import.xls"*/
			DBMS=XLS REPLACE; 
			GETNAMES=YES;
RUN;

data a1; set a; 
	if CPHFate>1 then delete; /* this step removes failures that may have been human-caused */
	if BandNum = '2541-57219' then delete; /* this step removes nests where chick found dead in nest */
run;

PROC IMPORT OUT=WORK.a2 /* import file with stand-level attributes */
    		DATAFILE= "&basedirectory.Stand treatment assignments_SAS import.xls"     
			/* file="Stand treatment assignments_SAS import.xls"*/
			DBMS=XLS REPLACE; 
RUN;

proc sort data=a1; by stand; run;
proc sort data=a2; by stand; run;

data a3; merge a1 a2; by stand; if CPHFate='.' then delete;
	if block = 'Forest Grove' then delete; /* not enough nests, only used in 2013 */
	if block = 'Grande Ronde' then delete; /* not enough nests, only used in 2013 */
	if bandnum ='1131-88636' then delete; /* randomly remove second radio-tagged nestling in nest for independence*/
	if bandnum ='1081-58519' then delete; /* randomly remove second radio-tagged nestling in nest for independence*/
	Freq=frequency*1; 
	drop frequency;
run;

***********************************************************************************************************************************************
Next step is to look at structure of data 
***********************************************************************************************************************************************;
/*
proc sort data=a3; by treatment; run;
 
proc univariate data = a3(where=(CPHFate=1));
	var ExpDays;
	by treatment;
	cdfplot Expdays;
	output out=CDFPlots;
run;

/* some basic tabulation about fate of bird etc */
/*proc sort data=a3; by bandnum; run;
proc means data=a3 noprint;
   by bandnum block treatment year;
   var start stop expdays;
   output out=birdstats
              min(start) =mindate
			  max(start) =maxdate
			  mean(expdays)=expdays
			  min(IntervalStatus)=alive
              mean(fate)=fate;
run;
proc print data=birdstats;
   title2 'statistics on individual birds';
run;

proc tabulate data=birdstats;
   title2 'summary of statistics on birds';
   class block treatment year alive;
   table treatment, alive;
run; 


proc tabulate data=a3 missing;
   title2 'some basic tabulations';
   class block treatment  year censor;
   table block*treatment*year, censor;
run;


proc print data=a3 (obs=10);
   title2 'some of the raw data';  
run;

next part tallies # birds per treatment
proc sort data=a3; by treatment bandnum; run;

proc means data=a3 noprint sum; 
	by treatment bandnum;
	var interval; 
	output out=a3000 (drop= _type_ _freq_) sum=sum; 
run;

proc freq data=a3000; tables treatment; run;


proc sort data=a3; by treatment bandnum; run;

proc means data=a3 noprint sum; 
	by treatment bandnum;
	var fate;
	output out=a3001 (drop= _type_ _freq_) sum=sum; 
run;

proc freq data=a3001; tables treatment*sum; run;
*/

/* There are multiple intervals for each id. We need to use the counting process form of proc phreg to account
   for the individual intervals and repeated measurements on each individual.
   This also allows us to use time-dependent covariates*/

/* The IntervalStatus variable is 0 if the bird dies in the interval; if the bird is alive in the interval and so 
   is "censored" */

***********************************************************************************************************************************************
Next step assesses survival based on year and treatment effects...includes covariates for block and for DOY of radio deployment
This does NOT include time-dependent covariates 
***********************************************************************************************************************************************;
proc phreg data=a3 plots=survival;
   title2 'with counting process formulation';
   class treatment block year bandnum;
   model (start, stop)*IntervalStatus(1) = year treatment block DOYDeploy / risklimits=both; /* risklimits request ci on hazard ratio */
run;


/* Show the equivalence between the two formulations with a simple model */
/* The results don't match quite up because expdayas doesn't quite match the totality of (start, stop), but close */

/*
proc phreg data=a3 plots=survival;
   title2 'with counting process formulation';
  class treatment ;
   model (start, stop)*IntervalStatus(1) = treatment;
run;


data a3temp;
   set a3; by bandnum;
   if last.bandnum;
   expdays2 = start-expstart ;/*adjust for last interval correction factor*/
*/
run;

/*proc phreg data=a3temp plots=survival;
   title2 'with basic formulation';
   class treatment ;
   model expdays2*IntervalStatus(1) = treatment;
run;*/


***********************************************************************************************************************************************
Next step assess proportional hazards assumption and calculates survival distribution function estimates in output database
All tree tests for equality of strata are significant, meaning treatments curves are not the same (as expected by different treatments)

Key is to look at curves and see if one treatment is rather different from the other for part of the epxosure period, and then those difference
change markedly (e.g., curves cross)...these curves appear to be fine, so visual inspection indicates proportional hazards assumption is supported
***********************************************************************************************************************************************;
proc lifetest data=a3 atrisk plots=survival(atrisk cb) outs=SDF;
	strata treatment;
	time ExpDays*CPHFate(0);
run;

***********************************************************************************************************************************************
Next step assesses survival based on year and treatment effects...includes covariates for block and for DOY of radio deployment
This does NOT include time-dependent covariates 
***********************************************************************************************************************************************;

/* CPHFate(0) is measured at the nest level, as is ExpDays so this model can't be used with the structure of a3 dataset */

/*proc phreg data=a3 plots=survival;
	title2 'Post-fledging survival';
   	title4 'Effect of treatment and year';
	class treatment block year bandnum;
	model ExpDays*CPHFate(0) = year treatment block DOYDeploy / risklimits=both; 
	random bandnum; /* bandnum is unique to each individual and is included for each interval measured */
*run;


***********************************************************************************************************************************************
Next step brings in vegetation and slash data to look at their influence as time-varying covariates on survival
***********************************************************************************************************************************************; 
PROC IMPORT OUT=WORK.b /* importing 2013-2014 juvenile veg data */
    		DATAFILE= "&basedirectory.PSWS post-fledging veg and behavior data_2013-2014_SAS import.xls"   
			/* file="PSWS post-fledging veg and behavior data_2013-2014_SAS import.xls"*/
			DBMS=XLS REPLACE; 
			GETNAMES=YES;
RUN;

data b1; set b;
	interval = visit*1; 
	Freq=frequency + 0; 
	drop frequency; 
run;

proc sort data=a3; by bandnum freq interval; run;
proc sort data=b1; by bandnum freq interval; run;

data b2; merge a3 b1; by bandnum freq interval; 
	if fate='.' then delete; 
	DateDiff=Interval-Visit; /* 0 for all of these measures...tells that interval and visit can be used interchangably in model*/
run;


***********************************************************************************************************************************************
Next step modifies dataset (following that of nest survival veg dataset) so that there is a single summed value for each interval within each bandnum
***********************************************************************************************************************************************; 
data b3; set b2; 
	keep bandnum interval
	plant1 plant1CovH plant1CovS plant1CovT plant2 plant2CovH plant2CovS plant2CovT 
	plant3 plant3CovH plant3CovS plant3CovT plant4 plant4CovH plant4CovS plant4CovT 
	plant5 plant5CovH plant5CovS plant5CovT plant6 plant6CovH plant6CovS plant6CovT
	plant7 plant7CovH plant7CovS plant7CovT plant8 plant8CovH plant8CovS plant8CovT
	plant9 plant9CovH plant9CovS plant9CovT plant10 plant10CovH plant10CovS plant10CovT
	plant11 plant11CovH plant11CovS plant11CovT plant12 plant12CovH plant12CovS plant12CovT;
run; 

data b4; set b3;
   array pspecies_in(12) $ plant1    - plant12; /* plant species ID */
   array pcoverH_in (12)   plant1covH plant2covH plant3covH plant4covH plant5covH plant6covH plant7covH plant8covH plant9covH plant10covH plant11covH plant12covH;  /* plant cover herb */
   array pcoverS_in (12)   plant1covS plant2covS plant3covS plant4covS plant5covS plant6covS plant7covS plant8covS plant9covS plant10covS plant11covS plant12covS;  /* plant cover shrub */
   array pcoverT_in (12)   plant1covT plant2covT plant3covT plant4covT plant5covT plant6covT plant7covT plant8covT plant9covT plant10covT plant11covT plant12covT;  /* plant cover tree */
   length species $10;
   do i=1 to 12;  /* read in the 12 cover values */
      species = pspecies_in(i);
      pcoverH = pcoverH_in(i) ; 
      pcoverS = pcoverS_in(i) ;
      pcoverT = pcoverT_in(i) ;
	  if species ^= ' ' and species ^= "NONE" then output;
   end;
   drop plant1 - plant12;
   drop plant1covH plant2covH plant3covH plant4covH plant5covH plant6covH plant7covH plant8covH plant9covH plant10covH plant11covH plant12covH;
   drop plant1covS plant2covS plant3covS plant4covS plant5covS plant6covS plant7covS plant8covS plant9covS plant10covS plant11covS plant12covS;
   drop plant1covT plant2covT plant3covT plant4covT plant5covT plant6covT plant7covT plant8covT plant9covT plant10covT plant11covT plant12covT;
   drop dummy i;
run;

/* Note that the data B4 is much larger than the number of individuals we have in A3 because for each 
	individual and interval we have percent cover of various plant species, i.e multiple rows for each nest */ 
/* This is eventually reduced to total cover over all species with 1 value/bandnum/interval */

data b5; set b4;
	wood=1; /* includes ALRU, ACMA, ACCI, SASP, PRSP, CONU, RHPU, COCO, AMAN, OECE, QUGA, ARME, FRLA, and SXSP */
	
	if species = '' then wood=0;
	if species = 'TODI' then wood=2;
	if species = 'ROSP' then wood=2;
	if species = 'RUSP' then wood=2;
	if species = 'VASP' then wood=2;
	if species = 'SYAL' then wood=2;
	if species = 'RISP' then wood=2;
	if species = 'HODI' then wood=2;
	if species = 'CYSC' then wood=2;
	if species = 'GASH' then wood=2;
	if species = 'MANE' then wood=2;
	if species = 'ARSP' then wood=2;
	if species = 'CEVE' then wood=2;
	if species = 'RHMA' then wood=2;
	if species = 'APAN' then wood=2;
	if species = 'RILO' then wood=2;
	if species = 'LOSP' then wood=2;
	if species = 'PSME' then wood=3;
	if species = 'TSHE' then wood=3;
	if species = 'ABPR' then wood=3;
	if species = 'FORB' then wood=4;
	if species = 'GRAS' then wood=5;
	if species = 'FERN' then wood=6;
	if pcoverH = '.' then pcoverH=0;
	if pcoverS = '.' then pcoverS=0;
	if pcoverT = '.' then pcoverT=0; 
	TotCover= pcoverH + pcoverS + pcoverT;
run;

proc sort data=b5;
	by bandnum interval; 
run;

proc means data=b5 noprint sum;
	by bandnum interval;
	var TotCover;
	output out=b6 (drop= _type_ _freq_) sum=SumVegCover;   
run;

***********************************************************************************************************************************************
Next step summarizes slash data into a summary measurement for slash depth and a summary measurement for slash cover
***********************************************************************************************************************************************; 
data b7; set b2; 
	keep bandnum interval SlashDepth SlashN SlashE SlashS SlashW SlashCovH FineSlashCovH log; 
	if SlashCovH = '.' then delete;
	run;

data b8; set b7;
	SlashDepthTot = SlashN + SlashE + SlashS + SlashW + SlashDepth;
	SlashMeanDepth = SlashDepthTot / 5; 
	SlashCovTot = FineSlashCovH + SlashCovH + log;
	SlashMeanCov = SlashCovTot / 4;
	drop SlashN SlashE SlashS SlashW SlashDepth SlashDepthTot SlashCovTot FineSlashCovH SlashCovH  log;
run;


***********************************************************************************************************************************************
Next step combines vegetative cover estimates for each interval with slash estimates  
***********************************************************************************************************************************************; 
proc sort data=b6; by bandnum interval; run;
proc sort data=b8; by bandnum interval; run;
data b9; merge b6 b8; by bandnum interval; run;

data b10; set b2;
	keep year nest interval start stop intervalstatus block stand bandnum DOYDeploy ExpStart ExpEnd ExpDays Fate CPHFate Censor Treatment hectares freq;
run;

proc sort data=b9; by bandnum interval; run;
proc sort data=b10; by bandnum interval; run;
data b11; merge b9 b10; by bandnum interval; run;

/* data B11 is the summary dataset that should be used to model time-varying covariates on fledgling survival */

/* proc print data=b11(obs=20); 
   title2 'part of the raw data data';
run; */

proc tabulate data=b11 missing; /* get an idea of what the range of vegetation cover is in the dataset for calculating range of HRs */
   class treatment;
	var sumvegcover;
	table treatment, sumvegcover * (n min mean max std stderr lclm uclm); 
run;

proc phreg data=b11 plots=survival;
   title2 'with counting process formulation';
   title4 'both years, veg cover only';
   class treatment block year bandnum;
   model (start, stop)*IntervalStatus(1) = year treatment block DOYDeploy SumVegCover / risklimit=wald;
   hazardratio  sumvegcover / units=20;
   hazardratio  sumvegcover / units=80;
   hazardratio  sumvegcover / units=140;
   hazardratio  sumvegcover / units=260;
   hazardratio  sumvegcover / units=320;
   hazardratio  sumvegcover / units=380;
run; 


***********************************************************************************************************************************************
Next step standardizes the vegetation covariates for both years on a mean=0 SD=1 scale 
***********************************************************************************************************************************************; 
proc standard data=b11 mean=0 std=1 out=b11_std;
   var sumvegcover;
run;

proc phreg data=b11_std plots=survival;
   title2 'with counting process formulation - standardized covariates';
   title4 'both years, veg cover only';
   class treatment block year bandnum;
   model (start, stop)*IntervalStatus(1) = year treatment block DOYDeploy SumVegCover / risklimit=wald;
   /* show how to oompute a customized hazard ratio */
   hazardratio  sumvegcover / units=.25; /* be careful...units are in means because of standardized covariates */
   hazardratio  sumvegcover / units=.50; /* be careful...units are in means because of standardized covariates */
   hazardratio  sumvegcover / units=.75; /* be careful...units are in means because of standardized covariates */
   hazardratio  sumvegcover / units=1; /* be careful...units are in means because of standardized covariates */
   hazardratio  sumvegcover / units=1.5; /* be careful...units are in means because of standardized covariates */
   hazardratio  sumvegcover / units=2; /* be careful...units are in means because of standardized covariates */
run;

/* why is the hazard ratio for treatment so large when we add sumvegcover ?*/
proc tabulate data=b11 missing;
   title2 'Investigate why treatment effect looks so large';
   class treatment;
   var sumvegcover;
   table treatment, sumvegcover*mean;
run;



***********************************************************************************************************************************************
Next step assesses vegetation and slash for 2014 only, as no slash measurements taken in 2013 
Only use slash cover and not slash depth because they are correlated at nest locations (r>0.40) 
***********************************************************************************************************************************************; 
data b12; set b11; if Year=2013 then delete; run;

proc tabulate data=b12 missing; /* get an idea of what the range of vegetation cover is in the dataset for calculating range of HRs */
   class treatment;
	var sumvegcover;
	table treatment, sumvegcover * (n min mean max std stderr lclm uclm); 
run;

proc tabulate data=b12 missing; /* get an idea of what the range of slash cover is in the dataset for calculating range of HRs */
   class treatment;
	var slashmeancov;
	table treatment, slashmeancov * (n min mean max std stderr lclm uclm); 
run;

proc phreg data=b12 plots=survival;
   title2 'with counting process formulation';
   title4 '2014, slash cover only';
   class treatment block bandnum;
   model (start, stop)*IntervalStatus(1) = treatment block DOYDeploy /*SlashMeanCov */ / itprint firth maxiter=1000 risklimit=wald;
run; 

proc phreg data=b12 plots=survival;
   title2 'with counting process formulation';
   title4 '2014, slash cover only';
   class treatment block bandnum;
   model (start, stop)*IntervalStatus(1) = treatment block DOYDeploy SlashMeanCov  / itprint firth maxiter=1000 risklimit=wald;
run; 

proc print data=b12; 
   where slashmeancov = .;
run;

data b12temp;
   set b12;
   length slashmissing $3;
   slashmissing = 'no';;
   if slashmeancov = . then slashmissing = 'yes';
run;
proc tabulate data=b12temp missing;
   title2 'compare missing slash vs slash present';
   class slashmissing;
   var intervalstatus expdays;
   table slashmissing, (intervalstatus expdays)*(n mean std);
run;


run;
proc tabulate data=b12 missing;
   class block stand treatment;
   table stand*treatment, block*n*f=5.0;
run;

proc print data=b12;
   title2 'some of the individual stand data';
   where stand in ("CHEF","FAIR","TSUN");
run;

proc phreg data=b12 plots=survival;
   title2 'with counting process formulation';
   title4 '2014, slash cover only - random effect of stand';
   class treatment block bandnum stand;
   model (start, stop)*IntervalStatus(1) = treatment block DOYDeploy SlashMeanCov / itprint firth maxiter=1000 risklimit=wald;
   random stand;
   footnote ' ';
run; 

proc phreg data=b12 plots=survival;
   title2 'with counting process formulation';
   title4 '2014, veg cover + slash';
   class treatment block bandnum;
   model (start, stop)*IntervalStatus(1) = treatment block DOYDeploy SumVegCover SlashMeanCov / itprint firth maxiter=1000 risklimit=wald;
   hazardratio  sumvegcover / units=40; 
   hazardratio  sumvegcover / units=60; 
   hazardratio  sumvegcover / units=80;  

   hazardratio  slashmeancov / units=5; 
   hazardratio  slashmeancov / units=10;
   hazardratio  slashmeancov / units=15;
   hazardratio  slashmeancov / units=20;
   hazardratio  slashmeancov / units=25;
run; 


***********************************************************************************************************************************************
Next step standardizes the vegetation and slash covariates for 2014 only on a mean=0 SD=1 scale
***********************************************************************************************************************************************; 
proc standard data=b12 out=b12_std mean=0 std=1;
   var SumVegCover SlashMeanCov;
run;

proc phreg data=b12_std plots=survival;
   title2 'with counting process formulation - standardized covariates';
   title4 '2014, veg cover + slash';
   class treatment block bandnum;
   model (start, stop)*IntervalStatus(1) = treatment block DOYDeploy SumVegCover SlashMeanCov / itprint firth maxiter=1000 risklimit=wald; 
   hazardratio  sumvegcover / units=.25; /* be careful...units are in means because of standardized covariates */
   hazardratio  sumvegcover / units=.50; /* be careful...units are in means because of standardized covariates */
   hazardratio  sumvegcover / units=.75; /* be careful...units are in means because of standardized covariates */
   hazardratio  sumvegcover / units=1; /* be careful...units are in means because of standardized covariates */
   hazardratio  sumvegcover / units=1.5; /* be careful...units are in means because of standardized covariates */
   hazardratio  sumvegcover / units=2; /* be careful...units are in means because of standardized covariates */

   hazardratio  slashmeancov / units=.25; /* be careful...units are in means because of standardized covariates */
   hazardratio  slashmeancov / units=.50; /* be careful...units are in means because of standardized covariates */
   hazardratio  slashmeancov / units=.75; /* be careful...units are in means because of standardized covariates */
   hazardratio  slashmeancov / units=1; /* be careful...units are in means because of standardized covariates */
   hazardratio  slashmeancov / units=1.5; /* be careful...units are in means because of standardized covariates */
   hazardratio  slashmeancov / units=2; /* be careful...units are in means because of standardized covariates */
   footnote 'Add the Firth option and increase the number of iterations';
run;

ods pdf close;
