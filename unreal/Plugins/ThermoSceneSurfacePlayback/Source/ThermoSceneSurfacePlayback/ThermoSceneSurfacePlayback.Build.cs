using UnrealBuildTool;
public class ThermoSceneSurfacePlayback : ModuleRules
{
    public ThermoSceneSurfacePlayback(ReadOnlyTargetRules Target) : base(Target)
    {
        PCHUsage = PCHUsageMode.UseExplicitOrSharedPCHs;
        PublicDependencyModuleNames.AddRange(new string[] {"Core", "CoreUObject", "Engine", "ProceduralMeshComponent"});
        PrivateDependencyModuleNames.AddRange(new string[] {"Json"});
    }
}
