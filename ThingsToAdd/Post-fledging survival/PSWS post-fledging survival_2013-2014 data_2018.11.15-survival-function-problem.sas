
***********************************************************************************************************************************************
This program was initially created in April 2015 by Jim Rivers to evaluate nest juvenile survival for 
PSWS data collected during 2013-14 field seasons
***********************************************************************************************************************************************;

dm 'log'    clear;
dm 'output' clear;
proc datasets kill; run; /* remove all temporary files when job starts again */


ods pdf file='PSWS post-fledging survival_2013-2014 data_2018.11.15-survival-function-problem.pdf';

PROC IMPORT OUT=WORK.a /* importing 2013-2014 juvenile survival data */
    		/*DATAFILE= "C:\Users\riversj.SPYDER\Documents\Jim\Intensive Forest Management\Avian demography\Projects\White-crowned Sparrows\
              Demography\Data analysis\PSWS post-fledging survival data_2013-2014_SAS import.xls" */  
			DATAFILE= "PSWS post-fledging survival data_2013-2014_SAS import.xls"  
            DBMS=XLS REPLACE; 
			GETNAMES=YES;
RUN;

data a1; set a; 
	if CPHFate>1 then delete; /* this step removes failures that may have been human-caused */
	if BandNum = '2541-57219' then delete; /* this step removes nests where chick found dead in nest */
run;

PROC IMPORT OUT=WORK.a2 /* import file with stand-level attributes */
    		/* DATAFILE= "C:\Users\riversj.SPYDER\Documents\Jim\Intensive Forest Management\Avian demography\Projects\
               White-crowned Sparrows\Demography\Data analysis\Stand treatment assignments_SAS import.xls"  */  
    		DATAFILE= "Stand treatment assignments_SAS import.xls"    
			DBMS=XLS REPLACE; 
			GETNAMES=YES;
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
Next step provides output on survival curves for MS figure
***********************************************************************************************************************************************;
proc sort data=a3; by treatment; run;
 
proc univariate data = a3(where=(CPHFate=1));
	var ExpDays;
	by treatment;
	cdfplot Expdays;
	output out=CDFPlots;
run;


***********************************************************************************************************************************************
Next step is to look at structure of data 
***********************************************************************************************************************************************;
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
This is the "Design" model for post-fledging survival in Table S1 of Sparrow demography MS
***********************************************************************************************************************************************;

ods output ParameterEstimates=out1;

/* If you want etimates of survival for a particular time point, you need to create a dummy set of variables
   with the covarites of interest, but FREQ/censoring varible set to missing */ 


data predict;
   length treatment $13. block $12.;
   format treatment $13. block $12.;
   format year best7.;
   input treatment $ block $&  year DOYDeploy Stype $ ;
   datalines;
1Control    Black Rock  2013  159 Predict
1Control    Black Rock  2013  160 Predict
1Control    Black Rock  2013  165 Predict
1Control    Black Rock  2013  170 Predict
1Control    Black Rock  2013   10 Predict
3Moderate   Black Rock  2013  160 Predict
;;;;

proc print data=predict;
   title2 'Predicted values for survivor function';
run;

data temp;  /* add the predicted dataset to the observed data */
   set predict a3;
run;

proc phreg data=temp plots=survival;
   title2 'with counting process formulation';
   title4 'This is the "Design" model for post-fledging survival';
   
   class treatment block year bandnum;
   model (start, stop)*IntervalStatus(1) = treatment year block DOYDeploy / risklimits=both; /* risklimits request ci on hazard ratio */
   baseline out=pred1 covariates=predict  survival=survival lower=lcl upper=ucl /rowid=_obs_;
   lsmeans ;
run;

proc print data=pred1;
  title5 'estimated survival function using baseline statement';
run;







/* See the paper in JOSS v61 available at https://www.jstatsoft.org/article/view/v061c01 */
/* Does not run because there are no time varying covariates in this model... */
*%include "v61c01-code/coxtvc.sas";run;

options mprint; run;
%macro vardefn; /* time variable covariate defintion*/

%mend;

*%coxtvc(data=a3, 
        y=(start, stop)*IntervalStatus(1),
		x=treatment year block DOYDeploy,
		tvvar=  ,/* time varying covariates */
		nontvvar=treatment year block DOYDeploy, /* non time varying covariates */
		covs=predict,  /* where to estimate survival at */
		addstmts=%str(class treatment block year;)
		)
run;

*proc print data=SurvEsts;
*  title2 'output from cotvc';
*run;


*data out2; set out1;
*	lcl = estimate-1.96*stderr;
*	ucl = estimate+1.96*stderr;
*run;
 


  
ods pdf close;
