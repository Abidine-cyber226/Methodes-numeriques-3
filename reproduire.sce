// Relance avec exec("reproduire.sce",-1).
racine=get_absolute_file_path("reproduire.sce");
exec(racine+"contributions/NIKIEMA_Joris/poisson1d.sci",-1);
exec(racine+"contributions/SORGHO_Abidine/chaleurFTCS.sci",-1);
exec(racine+"contributions/SORGHO_Abidine/ondes1d.sci",-1);
sortie=racine+"contributions/NIKIEMA_Joris/resultats"+filesep();
if ~isdir(sortie) then mkdir(sortie); end
exec(racine+"contributions/NIKIEMA_Joris/analyse.sce",-1);
sortie=racine+"contributions/SORGHO_Abidine/resultats"+filesep();
if ~isdir(sortie) then mkdir(sortie); end
exec(racine+"contributions/SORGHO_Abidine/analyse.sce",-1);
mprintf("REPRODUCTION_TP03_OK
");
