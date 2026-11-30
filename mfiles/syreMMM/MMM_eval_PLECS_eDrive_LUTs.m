
function MMM_eval_PLECS_eDrive_LUTs(motorModel)


    
    disp('Extending Flux Maps...');
    
   [Maps4Q] = MMM_eval_PLECS_4Q_Maps(motorModel);
    
    disp('Computing dqt LUTs...')
    
    MMM_eval_PLECS_dqtmodel(Maps4Q);
    
    disp('Computed dqt LUTs...')
    
    disp('Computing dq LUTs...')
    
    MMM_eval_PLECS_dqmodel(motorModel)
    
    disp('Computed dq LUTs...')
    
    disp('Completed')

end
