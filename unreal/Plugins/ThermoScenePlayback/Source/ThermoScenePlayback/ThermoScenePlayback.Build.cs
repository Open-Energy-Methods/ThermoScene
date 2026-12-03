using UnrealBuildTool;
public class ThermoScenePlayback : ModuleRules
{
    public ThermoScenePlayback(ReadOnlyTargetRules Target) : base(Target)
    {
        PCHUsage = PCHUsageMode.UseExplicitOrSharedPCHs;
        PublicDependencyModuleNames.AddRange(new string[] {"Core", "CoreUObject", "Engine"});
    }
}
